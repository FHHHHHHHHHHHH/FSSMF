`timescale 1ns/1ps
// FOLDED=1: four engines, one four-sample beat / two clocks.
// FOLDED=0: eight identical engines, one beat / clock (fair arithmetic baseline).
// All ports are synchronous to clk. ce freezes the entire datapath on backpressure.
// Config command: [63:62] op, [61] bank, [60:53] address, [40:0] payload.
// op 0: main address {3'b0,mode,tap[1:0],power[1:0]}, payload {imag18,real18}.
// op 1: residual address {5'b0,mode,slot[1:0]}, payload {enable,delay2,power2,imag18,real18}.
// op 2: commit the explicit bank, op 3: rejected. No implicit bank toggles.
module cm_dm_dpd_shared_core #(
    parameter integer FOLDED=1,
    parameter integer INDEPENDENT=0,
    parameter integer SLOTS=2,
    parameter integer SLOT_BUS=(SLOTS>0 ? SLOTS : 1)
)(
    input wire clk, resetn,
    input wire [127:0] s0_data,s1_data,
    input wire s_valid, enable,
    output wire s_ready,
    output reg [127:0] m0_data,m1_data,
    output reg m_valid,
    input wire m_ready,
    input wire [63:0] cfg_data,
    input wire cfg_valid,
    output wire cfg_ready,
    output reg active_bank,
    output reg cfg_error
);
    localparam integer META_W=258;
    reg [35:0] main_coeff [0:1][0:31];
    reg [40:0] slot_coeff [0:1][0:7];
    reg [5:0] references [0:1];
    reg out_bank, input_phase;
    wire ce=!m_valid || m_ready;
    wire accept=s_valid && s_ready;
    assign s_ready=resetn && ce && (!FOLDED || !input_phase);
    wire [1:0] cfg_op=cfg_data[63:62];
    wire cfg_bank=cfg_data[61];
    wire [7:0] cfg_addr=cfg_data[60:53];
    // Active writes are consumed with an error; old-bank writes wait for all
    // references, including a pending output, to retire. A stalled FIFO cannot
    // accidentally modify coefficients still used by an in-flight CM/DM pair.
    assign cfg_ready=resetn && (cfg_op[1] || cfg_bank==active_bank || references[cfg_bank]==0);
    integer b,a;
    always @(posedge clk) begin
        if(!resetn) begin
            active_bank<=0; cfg_error<=0; input_phase<=0;
            references[0]<=0; references[1]<=0;
            for(b=0;b<2;b=b+1) begin
                for(a=0;a<32;a=a+1)
                    main_coeff[b][a]<=((a==0)||(a==16)) ? 36'd16384 : 36'd0;
                for(a=0;a<8;a=a+1) slot_coeff[b][a]<=0;
            end
        end else begin
            if(ce) input_phase<=FOLDED && accept;
            for(b=0;b<2;b=b+1) begin
                case ({accept && active_bank==b,m_valid && m_ready && out_bank==b})
                    2'b10: references[b]<=references[b]+1'b1;
                    2'b01: references[b]<=references[b]-1'b1;
                    default: references[b]<=references[b];
                endcase
            end
            if(cfg_valid && cfg_ready) begin
                case(cfg_op)
                    0: if(cfg_bank!=active_bank && cfg_addr<32)
                           main_coeff[cfg_bank][cfg_addr[4:0]]<=cfg_data[35:0];
                       else cfg_error<=1;
                    1: if(cfg_bank!=active_bank && cfg_addr<8 && cfg_addr[1:0]<SLOTS)
                           slot_coeff[cfg_bank][cfg_addr[2:0]]<=cfg_data[40:0];
                       else cfg_error<=1;
                    2: active_bank<=cfg_bank;
                    default: cfg_error<=1;
                endcase
            end
        end
    end
    wire prep_valid;
    wire [511:0] prep_c,prep_d;
    wire [1151:0] prep_state;
    wire [287:0] prep_d_main_q;
    wire [META_W-1:0] prep_meta;
    cm_dm_state_4lane #(.INDEPENDENT(INDEPENDENT)) state_i(
        .clk(clk),.resetn(resetn),.ce(ce),.in_valid(accept),
        .branch0(s0_data),.branch1(s1_data),.in_meta({active_bank,enable,s0_data,s1_data}),
        .out_valid(prep_valid),.c_taps(prep_c),.d_taps(prep_d),
        .state_taps(prep_state),.d_main_q_taps(prep_d_main_q),.out_meta(prep_meta)
    );
    reg dm_pending;
    reg [511:0] held_c,held_d;
    reg [1151:0] held_state;
    reg [287:0] held_d_main_q;
    reg [META_W-1:0] held_meta;
    wire mode=FOLDED && dm_pending;
    wire issue_valid=prep_valid || (FOLDED && dm_pending);
    wire [511:0] issue_c=mode ? held_c : prep_c;
    wire [511:0] issue_d=mode ? held_d : prep_d;
    wire [1151:0] issue_state=mode ? held_state : prep_state;
    wire [287:0] issue_d_main_q=mode ? held_d_main_q : prep_d_main_q;
    wire [287:0] issue_c_main_q;
    genvar main_q_index;
    generate for(main_q_index=0;main_q_index<16;main_q_index=main_q_index+1) begin: main_q_wires
        assign issue_c_main_q[main_q_index*18+:18]=issue_state[main_q_index*72+18+:18];
    end endgenerate
    wire [META_W-1:0] issue_meta=mode ? held_meta : prep_meta;
    wire bank=issue_meta[257];
    reg [META_W:0] meta_pipe [0:11];
    integer j;
    always @(posedge clk) begin
        if(!resetn) dm_pending<=0;
        else if(ce) begin
            dm_pending<=FOLDED && prep_valid;
            if(prep_valid) begin
                held_c<=prep_c; held_d<=prep_d; held_state<=prep_state; held_meta<=prep_meta;
                held_d_main_q<=prep_d_main_q;
            end
            meta_pipe[0]<={mode,issue_meta};
            for(j=1;j<12;j=j+1) meta_pipe[j]<=meta_pipe[j-1];
        end
    end
    wire [575:0] coeff_c,coeff_d,coeff_selected;
    wire [SLOT_BUS*41-1:0] slots_c,slots_d,slots_selected;
    genvar k,l;
    generate for(k=0;k<16;k=k+1) begin: read_coeff
        assign coeff_c[k*36+:36]=main_coeff[bank][k];
        assign coeff_d[k*36+:36]=main_coeff[bank][16+k];
    end
    for(k=0;k<SLOT_BUS;k=k+1) begin: read_slot
        assign slots_c[k*41+:41]=slot_coeff[bank][k];
        assign slots_d[k*41+:41]=slot_coeff[bank][4+k];
    end endgenerate
    assign coeff_selected=mode ? coeff_d : coeff_c;
    assign slots_selected=mode ? slots_d : slots_c;
    wire [3:0] engine_valid;
    wire signed [31:0] ec_i [0:3],ec_q [0:3],ed_i [0:3],ed_q [0:3];
    reg signed [31:0] held_cm_i [0:3],held_cm_q [0:3];
    generate for(l=0;l<4;l=l+1) begin: lane
        cm_dm_mode_engine #(.SLOTS(SLOTS)) engine(
            .clk(clk),.resetn(resetn),.ce(ce),.in_valid(issue_valid),
            .self_taps(mode ? issue_d[l*128+:128] : issue_c[l*128+:128]),
            .cross_taps(mode ? issue_c[l*128+:128] : issue_d[l*128+:128]),
            .main_q_taps(mode ? issue_d_main_q[l*72+:72] : issue_c_main_q[l*72+:72]),
            .state_taps(issue_state[l*288+:288]),.coefficients(coeff_selected),
            .residuals(slots_selected),.out_valid(engine_valid[l]),.out_i(ec_i[l]),.out_q(ec_q[l])
        );
        if(!FOLDED) begin: parallel_mode
            cm_dm_mode_engine #(.SLOTS(SLOTS)) engine_d(
                .clk(clk),.resetn(resetn),.ce(ce),.in_valid(issue_valid),
                .self_taps(issue_d[l*128+:128]),.cross_taps(issue_c[l*128+:128]),
                .main_q_taps(issue_d_main_q[l*72+:72]),
                .state_taps(issue_state[l*288+:288]),.coefficients(coeff_d),
                .residuals(slots_d),.out_valid(),.out_i(ed_i[l]),.out_q(ed_q[l])
            );
        end else begin
            assign ed_i[l]=ec_i[l]; assign ed_q[l]=ec_q[l];
        end
    end endgenerate
    function automatic [15:0] reconstruct;
        input signed [31:0] c,d;
        input subtract;
        reg signed [32:0] value;
        begin
            if(subtract) value={c[31],c}-{d[31],d};
            else value={c[31],c}+{d[31],d};
            if(value>32767) reconstruct=16'h7fff;
            else if(value< -32768) reconstruct=16'h8000;
            else reconstruct=value[15:0];
        end
    endfunction
    integer lane_index;
    always @(posedge clk) begin
        if(!resetn) begin m_valid<=0; m0_data<=0; m1_data<=0; out_bank<=0; end
        else if(ce) begin
            m_valid<=engine_valid[0] && (!FOLDED || meta_pipe[11][258]);
            if(engine_valid[0]) begin
                for(lane_index=0;lane_index<4;lane_index=lane_index+1) begin
                    if(FOLDED && !meta_pipe[11][258]) begin
                        held_cm_i[lane_index]<=ec_i[lane_index]; held_cm_q[lane_index]<=ec_q[lane_index];
                    end
                    if(!FOLDED || meta_pipe[11][258]) begin
                        out_bank<=meta_pipe[11][257];
                        if(!meta_pipe[11][256]) begin
                            m0_data<=meta_pipe[11][255:128]; m1_data<=meta_pipe[11][127:0];
                        end else begin
                            m0_data[lane_index*32+:16]<=reconstruct(FOLDED ? held_cm_i[lane_index] : ec_i[lane_index],ed_i[lane_index],0);
                            m0_data[lane_index*32+16+:16]<=reconstruct(FOLDED ? held_cm_q[lane_index] : ec_q[lane_index],ed_q[lane_index],0);
                            m1_data[lane_index*32+:16]<=reconstruct(FOLDED ? held_cm_i[lane_index] : ec_i[lane_index],ed_i[lane_index],1);
                            m1_data[lane_index*32+16+:16]<=reconstruct(FOLDED ? held_cm_q[lane_index] : ec_q[lane_index],ed_q[lane_index],1);
                        end
                    end
                end
            end
        end
    end
endmodule
