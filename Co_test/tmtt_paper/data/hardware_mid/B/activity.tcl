run 797.527156000 ns
if {[get_value /tb_tradeoff/power_window] != 1} {error {SAIF outside data window}}
open_saif activity.saif
log_saif [get_objects -r /tb_tradeoff/dut/*]
run 5555.556352000 ns
close_saif
run all
quit
