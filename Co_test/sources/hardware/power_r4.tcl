# Reuse the routed, run-time programmable R4 core; apply only the matching SAIF.
if {$argc != 2} {error "Arguments: routed_checkpoint clock_period_ns"}
lassign $argv checkpoint period
set_param general.maxThreads 2
open_checkpoint $checkpoint
create_clock -name clk -period $period [get_ports clk]
set_clock_uncertainty 0.10 [get_clocks clk]
read_saif -strip_path tb_tradeoff/dut [file normalize activity.saif]
report_power -verbose -file power_saif.rpt
report_timing_summary -delay_type min_max -max_paths 1 -file timing.rpt
report_utilization -file resources.rpt
puts "CURRENT_R4_POWER_COMPLETE"
close_design
