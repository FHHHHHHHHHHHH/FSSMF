# Vivado 2020.2 R4 out-of-context synthesis and implementation.
if {$argc < 1 || $argc > 2} {
    error "Usage: build_r4.tcl A|B|C|D ?output_root?"
}

set arch [string toupper [lindex $argv 0]]
switch -- $arch {
    A { lassign {1 0 184.32} independent folded frequency }
    B { lassign {0 0 184.32} independent folded frequency }
    C { lassign {0 1 368.64} independent folded frequency }
    D { lassign {1 1 368.64} independent folded frequency }
    default { error "Unknown R4 architecture: $arch. Expected A, B, C, or D." }
}

set script_dir [file dirname [file normalize [info script]]]
set repo [file dirname $script_dir]
set rtl_dir [file join $repo Co_test sources hardware]
set out_root [file join $repo build hardware]
if {$argc == 2} {
    set out_root [file normalize [lindex $argv 1]]
}
set out_dir [file join $out_root $arch]
file mkdir $out_dir
cd $out_dir

set part xczu28dr-ffvg1517-2-e
create_project -in_memory -part $part
set_param general.maxThreads 4
foreach module {cm_dm_state_4lane cm_dm_mode_engine cm_dm_dpd_shared_core} {
    read_verilog -sv [file join $rtl_dir [format %s.sv $module]]
}

set period [expr {1000.0 / $frequency}]
set xdc [open clock.xdc w]
puts $xdc [format {create_clock -name clk -period %s [get_ports clk]} $period]
puts $xdc {set_clock_uncertainty 0.10 [get_clocks clk]}
close $xdc
read_xdc clock.xdc

synth_design -mode out_of_context -top cm_dm_dpd_shared_core -part $part \
    -generic INDEPENDENT=$independent -generic FOLDED=$folded -generic SLOTS=2
report_utilization -file utilization_synth.rpt
report_utilization -hierarchical -file utilization_hier_synth.rpt
report_timing_summary -delay_type min_max -max_paths 10 -report_unconstrained -file timing_synth.rpt
write_checkpoint -force synth.dcp

opt_design
place_design
phys_opt_design
route_design
report_utilization -file utilization_routed.rpt
report_utilization -hierarchical -file utilization_hier_routed.rpt
report_timing_summary -delay_type min_max -max_paths 20 -report_unconstrained -file timing_routed.rpt
report_drc -file drc.rpt
report_power -file power_estimate.rpt
write_checkpoint -force routed.dcp
puts "R4_OOC_COMPLETE ARCH=$arch INDEPENDENT=$independent FOLDED=$folded OUT=$out_dir"
