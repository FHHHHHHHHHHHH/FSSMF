# 非对称 AB/C Chireix OPA

输入为两路 PA 的入射射频功率和差模相位 `phi_1 - phi_2`。计算返回合路射频功率、漏极效率 DE 和功率附加效率 PAE。默认功率单位为 dBm，设置 `power_unit="W"` 可使用瓦特。DE 和 PAE 均用百分数表示。标量接口与联调共用 [OPA 模型](../../Co_test/sources/opa_model.py)。

在仓库根目录运行以下命令。

```powershell
python -m pip install -r Co_test/requirements.txt
python -B models/chireix_opa/test_OPA_model.py
```

```python
from Co_test.sources.opa_model import opa

pout_w, de_pct, pae_pct, details = opa(
    1.0, 1.0, 40.0, power_unit="W", return_details=True
)
pdc_w = details["P_DC_W"]
```

[原建模推导](2_2_1_opa.md)介绍三端口导纳、器件电流、膝点压缩和一阶热状态。[验证脚本](verify_asymmetric_opa_en.py)使用同一模型求解器，并补算原绘图所用的并联阻抗和支路诊断。原图中的单支路效率曲线采用理论回退参考。可用以下命令生成新图，默认输出到仓库的 `build/opa_verification/`。

```powershell
python -B models/chireix_opa/verify_asymmetric_opa_en.py
```

原图包括[差相扫描](fig1_pure_phase_sweep_family.png)、[混合轨迹](fig2_eq2_38_optimal_mixed_mode.png)、[负载调制](fig3_admittance_load_modulation.png)、[辅路开启](fig4_class_c_kink_amam_ampm.png)和[能量平衡与热状态](fig5_indep_energy_and_thermal.png)。
