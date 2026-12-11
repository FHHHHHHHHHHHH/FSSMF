`timescale 1ns/1ps
// One reconfigurable mode pipeline, initiation interval 1.
// Main coefficients: signed 18-bit, 14 fractional bits. State: signed Q2.16.
// Four independent complex cubic Horner gains (four memory taps).
// SLOTS physical cross-mode pipelines; descriptor {enable,delay[1:0],power[1:0]}.
// The caller alternates CM and DM, including coefficients and descriptors.
module cm_dm_mode_engine #(
    parameter integer SLOTS = 2,
    parameter integer SLOT_BUS = (SLOTS>0 ? SLOTS : 1)
)(
    input wire clk, resetn, ce, in_valid,
    input wire [127:0] self_taps, cross_taps,
    input wire [71:0] main_q_taps,
    input wire [287:0] state_taps,
    input wire [575:0] coefficients,
    input wire [SLOT_BUS*41-1:0] residuals,
    output wire out_valid,
    output wire signed [31:0] out_i, out_q
);
    function automatic signed [17:0] horner_add;
        input signed [35:0] product;
        input signed [17:0] coefficient;
        reg signed [18:0] value;
        begin
            // q is clamped to [0,65536] and the gain is signed 18-bit.
            // After >>16 the product lies in [-131072,131071]; its sum
            // with one coefficient fits signed 19-bit exactly. Detect sign
            // overflow directly, avoiding wide comparator/carry chains.
            value = $signed(product[34:16]) + {coefficient[17],coefficient};
            if(value[18] != value[17]) horner_add={value[18],{17{~value[18]}}};
            else horner_add=value[17:0];
        end
    endfunction
    function automatic signed [15:0] feature_quantize;
        input signed [33:0] product;
        reg signed [17:0] value;
        begin
            value=product>>>16;
            if(value>32767) feature_quantize=16'sd32767;
            else if(value< -32768) feature_quantize=-16'sd32768;
            else feature_quantize=value[15:0];
        end
    endfunction
    // Always pad to eight terms: supports 0..3 residual slots per mode.
    reg [11:0] valid;
    wire signed [31:0] term_i [0:7],term_q [0:7];
    reg signed [31:0] sum1_i [0:3],sum1_q [0:3];
    reg signed [31:0] sum2_i [0:1],sum2_q [0:1];
    reg signed [31:0] sum3_i,sum3_q;
    assign out_valid=valid[11]; assign out_i=sum3_i; assign out_q=sum3_q;
    integer n;
    always @(posedge clk) begin
        if(!resetn) valid<=0;
        else if(ce) begin
            valid<={valid[10:0],in_valid};
            for(n=0;n<4;n=n+1) begin
                sum1_i[n]<=term_i[2*n]+term_i[2*n+1];
                sum1_q[n]<=term_q[2*n]+term_q[2*n+1];
            end
            for(n=0;n<2;n=n+1) begin
                sum2_i[n]<=sum1_i[2*n]+sum1_i[2*n+1];
                sum2_q[n]<=sum1_q[2*n]+sum1_q[2*n+1];
            end
            sum3_i<=sum2_i[0]+sum2_i[1]; sum3_q<=sum2_q[0]+sum2_q[1];
        end
    end
    genvar t,s;
    generate for(t=0;t<4;t=t+1) begin: tap
        reg [31:0] x [0:6];
        reg signed [17:0] q [0:4];
        reg [35:0] c0 [0:5],c1 [0:3],c2 [0:1],c3;
        (* use_dsp="yes" *) reg signed [35:0] p3_i,p3_q,p2_i,p2_q,p1_i,p1_q;
        reg signed [17:0] h2_i,h2_q,h1_i,h1_q,h0_i,h0_q;
        (* use_dsp="yes" *) reg signed [33:0] ac,bd,ad,bc;
        reg signed [31:0] result_i,result_q;
        wire signed [34:0] real_wide={ac[33],ac}-{bd[33],bd};
        wire signed [34:0] imag_wide={ad[33],ad}+{bc[33],bc};
        assign term_i[t]=result_i; assign term_q[t]=result_q;
        integer k;
        always @(posedge clk) if(ce) begin
            x[0]<=self_taps[t*32+:32]; q[0]<=$signed(main_q_taps[t*18+:18]);
            c0[0]<=coefficients[(t*4)*36+:36];
            c1[0]<=coefficients[(t*4+1)*36+:36];
            c2[0]<=coefficients[(t*4+2)*36+:36];
            c3<=coefficients[(t*4+3)*36+:36];
            for(k=1;k<7;k=k+1) x[k]<=x[k-1];
            for(k=1;k<5;k=k+1) q[k]<=q[k-1];
            for(k=1;k<6;k=k+1) c0[k]<=c0[k-1];
            for(k=1;k<4;k=k+1) c1[k]<=c1[k-1];
            c2[1]<=c2[0];
            p3_i<=$signed(c3[17:0])*q[0]; p3_q<=$signed(c3[35:18])*q[0];
            h2_i<=horner_add(p3_i,$signed(c2[1][17:0]));
            h2_q<=horner_add(p3_q,$signed(c2[1][35:18]));
            p2_i<=h2_i*q[2]; p2_q<=h2_q*q[2];
            h1_i<=horner_add(p2_i,$signed(c1[3][17:0]));
            h1_q<=horner_add(p2_q,$signed(c1[3][35:18]));
            p1_i<=h1_i*q[4]; p1_q<=h1_q*q[4];
            h0_i<=horner_add(p1_i,$signed(c0[5][17:0]));
            h0_q<=horner_add(p1_q,$signed(c0[5][35:18]));
            ac<=$signed(x[6][15:0])*h0_i; bd<=$signed(x[6][31:16])*h0_q;
            ad<=$signed(x[6][15:0])*h0_q; bc<=$signed(x[6][31:16])*h0_i;
            result_i<=real_wide>>>14; result_q<=imag_wide>>>14;
        end
    end
    for(s=0;s<SLOTS;s=s+1) begin: slot
        wire [40:0] descriptor=residuals[s*41+:41];
        wire [1:0] delay_sel=descriptor[39:38],power_sel=descriptor[37:36];
        reg [31:0] x;
        reg signed [17:0] basis;
        reg [35:0] coefficient [0:2];
        (* use_dsp="yes" *) reg signed [33:0] feature_i,feature_q;
        reg signed [15:0] fi,fq;
        (* use_dsp="yes" *) reg signed [33:0] ac,bd,ad,bc;
        wire signed [34:0] real_wide={ac[33],ac}-{bd[33],bd};
        wire signed [34:0] imag_wide={ad[33],ad}+{bc[33],bc};
        reg signed [31:0] result_i [0:4],result_q [0:4];
        assign term_i[4+s]=result_i[4]; assign term_q[4+s]=result_q[4];
        integer k;
        always @(posedge clk) if(ce) begin
            x<=cross_taps[delay_sel*32+:32];
            basis<=$signed(state_taps[(delay_sel*4+power_sel)*18+:18]);
            coefficient[0]<=descriptor[40] ? descriptor[35:0] : 36'd0;
            coefficient[1]<=coefficient[0]; coefficient[2]<=coefficient[1];
            feature_i<=$signed(x[15:0])*basis; feature_q<=$signed(x[31:16])*basis;
            fi<=feature_quantize(feature_i); fq<=feature_quantize(feature_q);
            ac<=fi*$signed(coefficient[2][17:0]); bd<=fq*$signed(coefficient[2][35:18]);
            ad<=fi*$signed(coefficient[2][35:18]); bc<=fq*$signed(coefficient[2][17:0]);
            result_i[0]<=real_wide>>>14; result_q[0]<=imag_wide>>>14;
            for(k=1;k<5;k=k+1) begin result_i[k]<=result_i[k-1]; result_q[k]<=result_q[k-1]; end
        end
    end
    for(s=4+SLOTS;s<8;s=s+1) begin: unused_term
        assign term_i[s]=0; assign term_q[s]=0;
    end endgenerate
endmodule
