`timescale 1ns/1ps
// Command-domain state, A=0.5: q=4*|uc|^2, Q2.16, clipped to [0,1].
// This identity is NOT an assertion about distorted ADC feedback.
// Each valid beat advances four consecutive samples; bubbles do not advance memory.
module cm_dm_state_4lane #(
    parameter integer INDEPENDENT = 0,
    parameter integer META_W = 258
)(
    input wire clk, resetn, ce, in_valid,
    input wire [127:0] branch0, branch1,
    input wire [META_W-1:0] in_meta,
    output reg out_valid,
    output reg [511:0] c_taps, d_taps,
    output reg [1151:0] state_taps,
    output wire [287:0] d_main_q_taps,
    output reg [META_W-1:0] out_meta
);
    function automatic signed [15:0] half_sum;
        input signed [15:0] a,b;
        input subtract;
        reg signed [16:0] wide;
        begin
            if (subtract) wide = {a[15],a} - {b[15],b};
            else wide = {a[15],a} + {b[15],b};
            half_sum = wide >>> 1;
        end
    endfunction
    function automatic [17:0] normalized_q;
        input [31:0] a,b;
        reg [32:0] total;
        begin
            total = {1'b0,a}+{1'b0,b};
            normalized_q = (total >= 33'd268435456) ? 18'd65536 : (total >> 12);
        end
    endfunction
    reg [6:0] valid;
    reg [META_W-1:0] meta [0:6];
    reg [127:0] c [0:6], d [0:6];
    (* use_dsp = "yes" *) reg [31:0] sq_i [0:3], sq_q [0:3];
    reg [17:0] q [0:4][0:3];
    (* use_dsp = "yes" *) reg [35:0] q2_product [0:3], q3_product [0:3];
    reg [17:0] q2 [0:2][0:3], q3 [0:3];
    reg [31:0] hist_c [0:2], hist_d [0:2];
    reg [71:0] hist_state [0:2];
    wire [71:0] state_now [0:3];
    genvar g;
    generate for (g=0;g<4;g=g+1) begin: states
        assign state_now[g] = {q3[g],q2[2][g],q[4][g],18'd65536};
    end endgenerate
    // Independent DM needs only qd for its Horner recurrences. All residual
    // slots retain qc/qc^2/qc^3 from state_taps; no unused qd powers are built.
    generate if(INDEPENDENT) begin: independent_dm
        (* use_dsp = "yes" *) reg [31:0] d_sq_i [0:3], d_sq_q [0:3];
        reg [17:0] qd [0:4][0:3];
        reg [17:0] hist_qd [0:2];
        reg [287:0] qd_taps;
        assign d_main_q_taps=qd_taps;
        integer di,dj,dm,didx;
        always @(posedge clk) begin
            if(!resetn) begin
                qd_taps<=0;
                for(di=0;di<3;di=di+1) hist_qd[di]<=0;
            end else if(ce) begin
                for(di=0;di<4;di=di+1) begin
                    d_sq_i[di]<=$signed(d[0][32*di+:16])*$signed(d[0][32*di+:16]);
                    d_sq_q[di]<=$signed(d[0][32*di+16+:16])*$signed(d[0][32*di+16+:16]);
                    qd[0][di]<=normalized_q(d_sq_i[di],d_sq_q[di]);
                    for(dj=1;dj<5;dj=dj+1) qd[dj][di]<=qd[dj-1][di];
                end
                if(valid[6]) begin
                    for(di=0;di<4;di=di+1) begin
                        for(dm=0;dm<4;dm=dm+1) begin
                            didx=di-dm;
                            if(didx>=0) qd_taps[(di*4+dm)*18+:18]<=qd[4][didx];
                            else qd_taps[(di*4+dm)*18+:18]<=hist_qd[-didx-1];
                        end
                    end
                    for(di=0;di<3;di=di+1) hist_qd[di]<=qd[4][3-di];
                end
            end
        end
    end else begin: shared_dm
        for(g=0;g<16;g=g+1) begin: alias_qc
            assign d_main_q_taps[g*18+:18]=state_taps[g*72+18+:18];
        end
    end endgenerate
    integer i,j,m,idx;
    always @(posedge clk) begin
        if (!resetn) begin
            valid <= 0; out_valid <= 0;
            c_taps <= 0; d_taps <= 0; state_taps <= 0; out_meta <= 0;
            for(i=0;i<3;i=i+1) begin
                hist_c[i]<=0; hist_d[i]<=0;
                hist_state[i]<={54'd0,18'd65536};
            end
        end else if (ce) begin
            valid <= {valid[5:0],in_valid};
            meta[0] <= in_meta;
            for(i=1;i<7;i=i+1) begin
                meta[i]<=meta[i-1]; c[i]<=c[i-1]; d[i]<=d[i-1];
            end
            for(i=0;i<4;i=i+1) begin
                c[0][32*i+:16] <= half_sum($signed(branch0[32*i+:16]),$signed(branch1[32*i+:16]),0);
                c[0][32*i+16+:16] <= half_sum($signed(branch0[32*i+16+:16]),$signed(branch1[32*i+16+:16]),0);
                d[0][32*i+:16] <= half_sum($signed(branch0[32*i+:16]),$signed(branch1[32*i+:16]),1);
                d[0][32*i+16+:16] <= half_sum($signed(branch0[32*i+16+:16]),$signed(branch1[32*i+16+:16]),1);
                sq_i[i] <= $signed(c[0][32*i+:16])*$signed(c[0][32*i+:16]);
                sq_q[i] <= $signed(c[0][32*i+16+:16])*$signed(c[0][32*i+16+:16]);
                q[0][i] <= normalized_q(sq_i[i],sq_q[i]);
                for(j=1;j<5;j=j+1) q[j][i]<=q[j-1][i];
                q2_product[i] <= q[0][i]*q[0][i];
                q2[0][i] <= q2_product[i] >> 16;
                q2[1][i] <= q2[0][i]; q2[2][i] <= q2[1][i];
                q3_product[i] <= q2[0][i]*q[2][i];
                q3[i] <= q3_product[i] >> 16;
            end
            out_valid <= valid[6]; out_meta <= meta[6];
            if (valid[6]) begin
                for(i=0;i<4;i=i+1) begin
                    for(m=0;m<4;m=m+1) begin
                        idx = i-m;
                        if(idx>=0) begin
                            c_taps[(i*4+m)*32+:32] <= c[6][idx*32+:32];
                            d_taps[(i*4+m)*32+:32] <= d[6][idx*32+:32];
                            state_taps[(i*4+m)*72+:72] <= state_now[idx];
                        end else begin
                            c_taps[(i*4+m)*32+:32] <= hist_c[-idx-1];
                            d_taps[(i*4+m)*32+:32] <= hist_d[-idx-1];
                            state_taps[(i*4+m)*72+:72] <= hist_state[-idx-1];
                        end
                    end
                end
                for(i=0;i<3;i=i+1) begin
                    hist_c[i]<=c[6][(3-i)*32+:32];
                    hist_d[i]<=d[6][(3-i)*32+:32];
                    hist_state[i]<=state_now[3-i];
                end
            end
        end
    end
endmodule
