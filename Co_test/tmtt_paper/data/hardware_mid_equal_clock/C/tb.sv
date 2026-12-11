`timescale 1ns/1fs
// Template parameters are replaced in the runner-owned simulation directory.
module tb_tradeoff;
    localparam integer FOLDED=1, TAPS=4, DEGREE=3, SLOTS=2, BITS=18;
    localparam integer GAP=2;
    localparam real HALF_PERIOD=2.712674;
    reg clk=0;
    always #(HALF_PERIOD) clk=~clk;
    reg resetn=0,s_valid=0,m_ready=1,cfg_valid=0,stream_on=0,power_window=0;
    reg [255:0] s_data=0;
    reg [63:0] cfg_data=0;
    wire s_ready,m_valid,cfg_ready,active_bank,cfg_error;
    wire [127:0] m0,m1;
    cm_dm_dpd_shared_core #(.FOLDED(FOLDED),.INDEPENDENT(0),.SLOTS(SLOTS)
    ) dut(
        .clk(clk),.resetn(resetn),.s0_data(s_data[127:0]),.s1_data(s_data[255:128]),
        .s_valid(s_valid),.s_ready(s_ready),.enable(1'b1),
        .m0_data(m0),.m1_data(m1),.m_valid(m_valid),.m_ready(m_ready),
        .cfg_data(cfg_data),.cfg_valid(cfg_valid),.cfg_ready(cfg_ready),
        .active_bank(active_bank),.cfg_error(cfg_error));
    integer beats,commands,accepted=0,received=0,sent=0,ticks=0,cycles=0,last_accept=-1;
    integer input_fd,expected_fd,config_fd,output_fd,meta_fd,rc,i;
    reg [255:0] expected_word;
    reg [63:0] command_word;
    task send_config(input [63:0] word);
        begin
            @(negedge clk);cfg_data=word;cfg_valid=1;
            @(posedge clk);while(!cfg_ready) @(posedge clk);
            @(negedge clk);cfg_valid=0;
        end
    endtask
    always @(negedge clk) begin
        if(stream_on) begin
            s_valid=0;
            if(ticks%GAP==0) begin
                if(sent==32) power_window=1;
                if(sent==beats) begin power_window=0;stream_on=0;end
                else begin
                    rc=$fscanf(input_fd,"%h\n",s_data);
                    if(rc!=1) $fatal(1,"missing input");
                    s_valid=1;sent=sent+1;
                end
            end
            ticks=ticks+1;
        end
    end
    always @(posedge clk) if(resetn) begin
        cycles=cycles+1;
        if(cycles>beats*GAP+10000) $fatal(1,"watchdog");
        if(cfg_error) $fatal(1,"configuration error");
        if(s_valid && !s_ready) $fatal(1,"scheduled input not accepted");
        if(s_valid && s_ready) begin
            if(last_accept>=0 && cycles-last_accept!=GAP) $fatal(1,"incorrect sample spacing");
            last_accept=cycles;accepted=accepted+1;
        end
        if(m_valid && m_ready) begin
            rc=$fscanf(expected_fd,"%h\n",expected_word);
            if(rc!=1 || received>=accepted) $fatal(1,"unexpected output");
            $fdisplay(output_fd,"%064h",{m1,m0});
            if({m1,m0}!==expected_word) begin
                $display("MISMATCH beat=%0d got=%064h expected=%064h",received,{m1,m0},expected_word);
                $fatal(1,"integer oracle mismatch");
            end
            received=received+1;
        end
    end
    initial begin
        meta_fd=$fopen("replay_meta.txt","r");
        rc=$fscanf(meta_fd,"%d %d",beats,commands);$fclose(meta_fd);
        if(rc!=2 || beats!=544) $fatal(1,"invalid metadata");
        input_fd=$fopen("input.hex","r");expected_fd=$fopen("expected.hex","r");
        config_fd=$fopen("config.hex","r");output_fd=$fopen("rtl_output.hex","w");
        if(!input_fd || !expected_fd || !config_fd || !output_fd) $fatal(1,"missing input file");
        repeat(5) @(negedge clk);resetn=1;
        for(i=0;i<commands;i=i+1) begin
            rc=$fscanf(config_fd,"%h\n",command_word);
            if(rc!=1) $fatal(1,"missing configuration");
            send_config(command_word);
        end
        repeat(3) @(negedge clk);
        if(active_bank!==1'b1) $fatal(1,"bank was not committed");
        #0.01 stream_on=1;
        wait(received==beats);
        wait(stream_on==0);
        repeat(35) @(negedge clk);
        if(accepted!=beats || received!=beats) $fatal(1,"incomplete replay");
        $fclose(output_fd);
        $display("TRADEOFF RTL PASS: folded=%0d taps=%0d degree=%0d slots=%0d bits=%0d beats=%0d gap=%0d",FOLDED,TAPS,DEGREE,SLOTS,BITS,beats,GAP);
        $finish;
    end
endmodule
