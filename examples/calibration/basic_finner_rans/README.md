# Basic Finner RANS calibration

Scope: Basic Finner (Army-Navy finner, DREV-TM-9703 model), aero.method = cfd,
model = rans, IgnisYeet 0.5.0, fitted to the multiple-fit values of Table IX on
the development data; valid only for this configuration.

This is a worked example fitted to a reference, not a validation or a claim of
model accuracy. All eight Mach numbers are development data; leave-one-Mach-out
is not an independent test. Invalid RANS cases are excluded from fitting and
reported as predictions. The 1% target is not met. Do not apply this file to
another rocket or aerodynamic setup. Outside its Mach range the software holds
the edge correction and warns; this does not justify extrapolation.

Opt in with `--set aero.calibration=PATH/aero_calibration.csv`. Raw table files
remain uncalibrated. The full reference, residuals, uncertainty and JSON report
are in `doc/data/validation/basic_finner/calibration/rans/`. Reproduction commands
are in `doc/scripts/basic_finner_calibration.py` and the calibration chapter.
