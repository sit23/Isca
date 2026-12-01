module cloud_simple_mod

#ifdef INTERNAL_FILE_NML
  use mpp_mod, only: input_nml_file
#else
  use fms_mod, only: open_namelist_file, close_file
#endif

  use                fms_mod, only: stdlog, FATAL, WARNING, NOTE, error_mesg, &
                                    uppercase, check_nml_error
  use       time_manager_mod, only: time_type
  use     sat_vapor_pres_mod, only: compute_qs, lookup_es
  use       diag_manager_mod, only: register_diag_field, send_data
  use          constants_mod, only: CP_AIR, GRAV, RDGAS, RVGAS, HLV, KAPPA, RADIUS, TFREEZE
  use                lcl_mod, only: lcl
  use  large_scale_cloud_mod, only: large_scale_cloud_init, large_scale_cloud_diag, &
                                    large_scale_cloud_end, get_cf_rhcrit
  use marine_strat_cloud_mod, only: marine_strat_cloud_init, marine_strat_cloud_diag, &
                                    marine_strat_cloud_end
  use  cloud_cover_diags_mod, only: cloud_cover_diags_init, cloud_cover_diags, &
                                    cloud_cover_diags_end

  implicit none

  character(len=14), parameter :: mod_name_cld = "cloud_simple"

  logical :: do_init = .true.  ! Check if init needs to be run
  logical :: do_qcl_with_temp = .true.
  logical :: do_cloud_cover_diags = .true.
  logical :: do_add_stratocumulus = .false.

  ! Parameters to control the liquid cloud fraction
  real :: T_max = -5    ! Units in Celcius
  real :: T_min = -40   ! Units in Celcius
  character(len=16) :: liq_frac_method = 'linear' ! 'linear': ramp between T_min and T_max (Liu et al. 2021, default)
                                                  ! 'hu2010': CALIPSO sigmoid of Hu et al. (2010, JGR, Eq. 2), fraction
                                                  !   of supercooled-liquid cloud vs mid-layer temperature (50 % at -27 C)

  ! For effective cloud droplet radius
  real :: reff_liq = 14.0   ! micron
  real :: reff_ice = 25.0

  ! For in-cloud liquid water
  real :: qcl_val = 0.2     ! g/kg
  ! qcl_method: 'temp' (default, Liu et al. 2021: T ramp or height profile, see do_qcl_with_temp) |
  ! 'smith': Smith (1990)-type, in-cloud q = qcl_kappa * (1 - rhc) * qsat, rhc from the cf scheme (get_cf_rhcrit);
  ! optional cap qcl_smith_max (g/kg, <= 0 means no cap)
  character(len=16) :: qcl_method = 'temp'
  real :: qcl_kappa = 0.4
  real :: qcl_smith_max = -1.0
  ! Cold-cloud ice (30 Nov 2026): with do_ice_iwc_schiller, the in-cloud condensate is at least the in situ median
  ! cirrus IWC of Schiller et al. (2008, JGR 113, D24208, Table 2, "Median (all flights)", valid 183-250 K):
  ! IWC[ppmv] = 10**(iwc_c - iwc_a * iwc_b**T), converted to kg/kg by 0.622e-6 (H2O/air molar-mass ratio); T clipped
  ! to [183, 250] K. The minus sign is inferred (the extracted footnote reads "10(abT+c)"): it is the only form that
  ! gives IWC increasing with T and median < mean < maximum. Applied for T < iwc_t_max; the warm ramp is unchanged.
  logical :: do_ice_iwc_schiller = .false.
  real :: iwc_a = 68.4202, iwc_b = 0.983917, iwc_c = 2.81795, iwc_t_max = 250.0

  ! Convective cloud coupled to the convection scheme (Slingo 1987, QJRMS 113, 899-927, Eqs. 1-2 and Table 1).
  ! Default off. Cc = conv_cf_a + conv_cf_b * ln(P), P = convective precipitation (mm/day), 0 <= Cc <= conv_cf_max;
  ! Table 1 of Slingo (1987) gives Cc = 0.4 at 3.4 and 0.5 at 7.7 mm/day -> a = 0.246, b = 0.125.
  ! Base = LCL, top = level of zero buoyancy (from qe_moist_convection). Deep convection (top above conv_p_deep):
  ! conv_deep_frac*Cc fills LCL..top and the remaining (1-conv_deep_frac)*Cc is shallow, below conv_p_shallow_top;
  ! anvil cirrus 2*(Cc - 0.3) in the top layer if Cc > 0.4 (Slingo Eq. 2). Otherwise Cc fills LCL..top.
  ! Combined with the diagnosed cloud as cf = cf_conv + (1 - cf_conv) * cf (convective part saturated, Slingo Eq. 5 spirit).
  logical :: do_conv_cloud = .false.
  real :: conv_cf_a = 0.246, conv_cf_b = 0.125, conv_cf_max = 0.8
  real :: conv_deep_frac = 0.25, conv_p_deep = 40000.0, conv_p_shallow_top = 70000.0
  real :: conv_anvil_cc_min = 0.4, conv_anvil_c0 = 0.3, conv_anvil_fac = 2.0
  ! conv_env_rh: diagnose the RH-based (layer) cloud from the environment RH, RH_e = RH*(1 - Cc) (Slingo 1987, Eq. 5),
  ! so that the convective and layer clouds are not double counted. Default .false. keeps 2284ecff behaviour.
  logical :: conv_env_rh = .false.

  ! ----- outputs for baisc cloud diagnostics ----- !
  integer :: id_cf, id_reff_rad, id_frac_liq, id_qcl_rad, id_rh_in_cf, id_cf_conv

  namelist /cloud_simple_nml/ &
            T_min, T_max, reff_liq, reff_ice, liq_frac_method, &
            qcl_val, do_qcl_with_temp, qcl_method, qcl_kappa, qcl_smith_max, &
            do_ice_iwc_schiller, iwc_a, iwc_b, iwc_c, iwc_t_max, &
            do_add_stratocumulus, do_cloud_cover_diags, &
            do_conv_cloud, conv_cf_a, conv_cf_b, conv_cf_max, conv_deep_frac, conv_p_deep, &
            conv_p_shallow_top, conv_anvil_cc_min, conv_anvil_c0, conv_anvil_fac, conv_env_rh

  contains

  subroutine cloud_simple_init (axes, Time)
    type(time_type), intent(in)       :: Time
    integer, intent(in), dimension(4) :: axes
    integer :: io, ierr, nml_unit, stdlog_unit

#ifdef INTERNAL_FILE_NML
    read(input_nml_file, nml=cloud_simple_nml, iostat=io)
    ierr = check_nml_error(io, 'cloud_simple_nml')
#else
    if (file_exist('input.nml')) then
      nml_unit = open_namelist_file()
      ierr = 1
      do while (ierr /= 0)
        read(nml_unit, nml=cloud_simple_nml, iostat=io, end=10)
        ierr = check_nml_error(io, 'cloud_simple_nml')
      enddo
10    call close_file(nml_unit)
    endif
#endif
    stdlog_unit = stdlog()
    write(stdlog_unit, cloud_simple_nml)
    
    call error_mesg(mod_name_cld, 'Using SimCloud cloud scheme', NOTE)

    !register diagnostics
    id_cf = register_diag_field (mod_name_cld, 'cf', axes(1:3), Time, &
                    'Cloud fraction for the simple cloud scheme', 'unitless: values 0-1')
    id_frac_liq = register_diag_field (mod_name_cld, 'frac_liq', axes(1:3), Time, &
                    'Liquid cloud fraction (liquid, mixed-ice phase, ice)', 'unitless: values 0-1')
    id_reff_rad = register_diag_field (mod_name_cld, 'reff_rad', axes(1:3), Time, &
                    'Effective cloud particle radius', 'microns')
    id_qcl_rad = register_diag_field (mod_name_cld, 'qcl_rad', axes(1:3), Time, &
                    'Specific humidity of cloud liquid', 'kg/kg')
    id_rh_in_cf = register_diag_field (mod_name_cld, 'rh_in_cf', axes(1:3), Time, &
                    'RH as a percent', '%')

    id_cf_conv = register_diag_field (mod_name_cld, 'cf_conv', axes(1:3), Time, &
                   'Convective cloud fraction (Slingo 1987)', '0-1')

    call large_scale_cloud_init(axes, Time)

    if (do_add_stratocumulus) call marine_strat_cloud_init(axes, Time)

    if (do_cloud_cover_diags) call cloud_cover_diags_init(axes, Time)

    do_init = .false.  !initialisation completed

  end subroutine cloud_simple_init

  ! ====================== Main Cloud Subroutine ====================== !
  subroutine cloud_simple(p_half, p_full, Time, temp, q_hum, z_full, &
                          wg_full, psg, temp_2m, q_2m, rh_2m, klcls, ocean, &
                          cf, reff_rad, qcl_rad, klzbs, conv_rain)  ! outs, then optional ins
    real, intent(in),  dimension(:,:,:) :: temp, q_hum, p_full, p_half, z_full, wg_full
    real, intent(in),  dimension(:,:)   :: psg, temp_2m, q_2m, rh_2m
    integer, intent(in), dimension(:,:) :: klcls
    logical, intent(in), dimension(:,:) :: ocean
    type(time_type),   intent(in)       :: Time
    real, intent(out), dimension(:,:,:) :: cf, reff_rad, qcl_rad
    integer, intent(in), dimension(:,:), optional :: klzbs
    real, intent(in), dimension(:,:), optional :: conv_rain   ! convective precipitation, kg/m2/s
    real, dimension(size(temp,1), size(temp,2), size(temp,3)) :: qs, frac_liq, rh_in_cf, cf_conv
    logical :: used

    !check initiation has been done - ie read in parameters
    if (do_init) call error_mesg ('cloud_simple',  &
         'cloud_simple_init has not been called.', FATAL)

    ! Get the saturated specific humidity TOTAL (ie ice and vap) ***double check maths!
    call compute_qs(temp, p_full, qs)
    rh_in_cf = q_hum / qs

    call calc_liq_frac(temp, frac_liq)
    
    call calc_reff(frac_liq, reff_rad)

    cf_conv = 0.0
    if (do_conv_cloud) then
      if (.not. (present(klzbs) .and. present(conv_rain))) call error_mesg('cloud_simple', &
          'do_conv_cloud needs klzbs and conv_rain', FATAL)
      call calc_conv_cloud(p_full, klcls, klzbs, conv_rain, cf_conv)
    end if

    if (do_conv_cloud .and. conv_env_rh) then
      call large_scale_cloud_diag(p_full, psg, rh_in_cf * (1.0 - cf_conv), q_hum, qs, qcl_rad, wg_full, temp, cf, Time)
    else
      call large_scale_cloud_diag(p_full, psg, rh_in_cf, q_hum, qs, qcl_rad, wg_full, temp, cf, Time)
    end if

    if (do_add_stratocumulus) then
      call marine_strat_cloud_diag(temp, p_full, p_half, z_full, rh_in_cf, q_hum, &
              temp_2m, q_2m, rh_2m, psg, wg_full, klcls, cf, Time, ocean)
    end if

    if (do_conv_cloud) then
      cf = cf_conv + (1.0 - cf_conv) * cf
      if (id_cf_conv > 0) used = send_data(id_cf_conv, cf_conv, Time)
    end if

    call calc_qcl_rad(p_full, temp, cf, qcl_rad)
    if (trim(qcl_method) == 'smith') call calc_qcl_rad_smith(p_full, psg, temp, qs, cf, qcl_rad)

    if (do_cloud_cover_diags) call cloud_cover_diags(cf, p_full, p_half, Time)

    call output_cloud_diags(cf, reff_rad, frac_liq, qcl_rad, rh_in_cf, Time)

  end subroutine cloud_simple

  subroutine calc_conv_cloud(p_full, klcls, klzbs, conv_rain, cf_conv)
    ! Slingo (1987) convective cloud, see the namelist comment above. k = 1 is the model top.
    real, intent(in), dimension(:,:,:)    :: p_full
    integer, intent(in), dimension(:,:)   :: klcls, klzbs
    real, intent(in), dimension(:,:)      :: conv_rain
    real, intent(out), dimension(:,:,:)   :: cf_conv
    integer :: i, j, k, kb, kt
    real :: prate, cc

    cf_conv = 0.0
    do j = 1, size(cf_conv, 2)
      do i = 1, size(cf_conv, 1)
        prate = conv_rain(i,j) * 86400.0     ! kg/m2/s -> mm/day
        kb = klcls(i,j); kt = klzbs(i,j)
        if (prate <= 0.0 .or. kb < 1 .or. kt < 1 .or. kt >= kb .or. kb > size(cf_conv,3)) cycle
        cc = min(conv_cf_max, max(0.0, conv_cf_a + conv_cf_b * log(prate)))
        if (cc <= 0.0) cycle
        if (p_full(i,j,kt) < conv_p_deep) then
          do k = kt, kb
            if (p_full(i,j,k) >= conv_p_shallow_top) then
              cf_conv(i,j,k) = cc
            else
              cf_conv(i,j,k) = conv_deep_frac * cc
            end if
          end do
          if (cc > conv_anvil_cc_min) cf_conv(i,j,kt) = max(cf_conv(i,j,kt), &
               min(1.0, conv_anvil_fac * (cc - conv_anvil_c0)))
        else
          cf_conv(i,j,kt:kb) = cc
        end if
      end do
    end do
  end subroutine calc_conv_cloud

  subroutine calc_liq_frac(temp, frac_liq)
    real, intent(in),  dimension(:,:,:) :: temp
    real, intent(out), dimension(:,:,:) :: frac_liq
    frac_liq = liquid_fraction(temp)
  end subroutine calc_liq_frac

  elemental function liquid_fraction(temp) result(f)
    ! Liquid fraction of cloud as a function of temperature (K). Also used by the Socrates interface
    ! (socrates_rad_nml do_cloud_phase_split) so that the radiation sees the same phase partition.
    real, intent(in) :: temp
    real :: f, tc, p
    tc = temp - TFREEZE
    if (trim(liq_frac_method) == 'hu2010') then
      if (tc >= 0.0) then
        f = 1.0
      else if (tc <= -40.0) then
        f = 0.0
      else
        p = 5.3608 + 0.4025*tc + 0.08387*tc**2 + 0.007182*tc**3 + 2.39e-4*tc**4 + 2.87e-6*tc**5
        f = 1.0 / (1.0 + exp(-p))
      end if
    else   ! same operations as the original calc_liq_frac (bit-identical default)
      if (temp > TFREEZE + T_max) then
        f = 1.0
      else if (temp < TFREEZE + T_min) then
        f = 0.0
      else
        f = (temp - TFREEZE - T_min) / (T_max - T_min)
      end if
    end if
  end function liquid_fraction

  subroutine calc_reff(frac_liq, reff_rad)
    real, intent(in),  dimension(:,:,:) :: frac_liq
    real, intent(out), dimension(:,:,:) :: reff_rad

    reff_rad =  reff_liq * frac_liq + reff_ice * (1.0 - frac_liq)

  end subroutine calc_reff

  subroutine calc_qcl_rad(p_full, temp, cf, qcl_rad)
    ! calculate cloud water content
    real, intent(in),  dimension(:,:,:) :: p_full, cf, temp
    real, intent(out), dimension(:,:,:) :: qcl_rad
    real, dimension(size(temp,1), size(temp,2), size(temp,3)) :: in_cloud_qcl

    if (do_qcl_with_temp) then
      in_cloud_qcl =  qcl_val * (temp-220.0) / (280.0-220.0)
      in_cloud_qcl = MAX(3.0e-4, MIN(qcl_val, in_cloud_qcl)) / 1.0e3 ! convert to kg/kg
      if (do_ice_iwc_schiller) then
        where (temp < iwc_t_max) in_cloud_qcl = MAX(in_cloud_qcl, 0.622e-6 * &
             10.0**(iwc_c - iwc_a * iwc_b**MIN(MAX(temp, 183.0), 250.0)))
      end if
    else
      ! in_cloud_qcl as a function of height
      in_cloud_qcl = 3.0e-4 + (1.0-3.0e-4) * (p_full-2.0e4) / 8.0e4
      in_cloud_qcl = MAX(0.0, in_cloud_qcl/1.0e3) ! convert to kg/kg
    end if

    qcl_rad = cf * in_cloud_qcl

  end subroutine calc_qcl_rad

  subroutine calc_qcl_rad_smith(p_full, psg, temp, qs, cf, qcl_rad)
    real, intent(in),  dimension(:,:,:) :: p_full, temp, qs, cf
    real, intent(in),  dimension(:,:)   :: psg
    real, intent(out), dimension(:,:,:) :: qcl_rad
    real, dimension(size(temp,1), size(temp,2), size(temp,3)) :: rhc, in_cloud_qcl

    call get_cf_rhcrit(p_full, psg, temp, rhc)
    in_cloud_qcl = qcl_kappa * MAX(0.0, 1.0 - rhc) * qs
    if (qcl_smith_max > 0.0) in_cloud_qcl = MIN(in_cloud_qcl, qcl_smith_max / 1.0e3)
    qcl_rad = cf * in_cloud_qcl

  end subroutine calc_qcl_rad_smith

  subroutine output_cloud_diags(cf, reff_rad, frac_liq, qcl_rad, rh_in_cf, Time)
    real, intent(in), dimension(:,:,:) :: cf, reff_rad, frac_liq, qcl_rad, rh_in_cf
    type(time_type) , intent(in)       :: Time
    logical :: used

    if (id_cf > 0) then
      used = send_data (id_cf, cf, Time)
    endif
    if (id_reff_rad > 0) then
      used = send_data (id_reff_rad, reff_rad, Time)
    endif
    if (id_frac_liq > 0) then
      used = send_data (id_frac_liq, frac_liq, Time)
    endif
    if (id_qcl_rad > 0) then
      used = send_data (id_qcl_rad, qcl_rad, Time)
    endif
    if (id_rh_in_cf > 0) then
      used = send_data (id_rh_in_cf, rh_in_cf*100., Time)
    endif

  end subroutine output_cloud_diags

  subroutine cloud_simple_end()

    call large_scale_cloud_end()
    if (do_add_stratocumulus)  call marine_strat_cloud_end()
    if (do_cloud_cover_diags)  call cloud_cover_diags_end()

  end subroutine cloud_simple_end

end module cloud_simple_mod
