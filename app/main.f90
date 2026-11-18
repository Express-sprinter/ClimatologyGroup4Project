program check_fsml
  use fsml, only: fsml_norm_cdf, fsml_norm_ppf, fsml_t_ppf   ! fails to compile if FSML is missing
  use iso_fortran_env, only: dp => real64                    ! FSML uses double precision
  implicit none

  print *, "P(Z <= 1.96)      =", fsml_norm_cdf(1.96_dp)               ! expect ~0.975
  print *, "P(|Z| >= 1.25)    =", fsml_norm_cdf(1.25_dp, tail="two")   ! expect ~0.211 (lecture albedo p-value)
  print *, "Q(0.975)          =", fsml_norm_ppf(0.975_dp)              ! expect ~1.960
  print *, "t(0.975, df = 7)  =", fsml_t_ppf(0.975_dp, df=7.0_dp)      ! expect ~2.365
end program check_fsml