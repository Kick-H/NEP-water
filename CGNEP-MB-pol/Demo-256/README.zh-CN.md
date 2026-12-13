# Demo-256 | CGNEP-MB-pol 的单点力校验与 NVE 步长测试

[下载 Demo-256.zip](https://raw.githubusercontent.com/Kick-H/NEP-water/main/CGNEP-MB-pol/Demo-256/Demo-256.zip) 后解压，在 Demo-256 目录运行以下命令。只需 CPU 和 Python，推荐 Python 3.13。
请在独立的 Python 环境中安装依赖。若 pip 需要从源码编译 Calorine，请先准备 C++ 编译器。

```sh
python -m pip install -r requirements.txt
python example/demo.py
```

1. 初始构型来自训练集首帧，坐标已折回 20.2 Å 的立方周期盒。W 是水分子的类型标记，勿使用钨的原子质量。每个粒子的质量固定为 18.015 u。
2. 读取随包附带的势函数，检查初始势能和第一个粗粒化粒子的力。沿 x 方向分别移动 ±0.0001 Å，用能量差分核对解析力。
3. 以 5 fs 步长做 200 步 Langevin 预热，目标温度 300 K。去除质心平动后做 400 步 NVE。每 5 步采样，含起点共 81 帧。
4. 查看 `example/results/demo.png`，数据在同目录的 `thermo.csv`、`rdf.csv` 和 `summary.json`。再次运行会覆盖该输出目录内的同名文件。

初始势能约 −0.53660934 eV/珠，第一个粒子的 Fx 约 +0.34099799 eV/Å。程序对两项均使用 2×10⁻⁵ 的绝对容差，差分力容差为 10⁻⁴ eV/Å。总能量相对 NVE 起点的最大绝对偏差超过 5 meV/珠会中止，这是本教程的数值异常检查。参考结果保存在 `reference/`，由 Python 3.13.9、ASE 3.27.0、Calorine 3.3、NumPy 2.3.5 和 Matplotlib 3.10.6 生成。短轨迹的细节可能随平台变化。第一峰在 2–3.5 Å 内以 0.05 Å 分箱寻找。此处使用训练构型，仅验证计算流程，无法确定平衡结构、扩散系数或熔点。

## 步长对照

运行 `python example/demo.py --half-step`。预热保持相同，NVE 步长变为 2.5 fs，运行 800 步，每 10 步采样。结果在 `example/results_half/`，参考数据在 `reference_half/`。本次两条轨迹从相同的预热终态出发，时长和采样时刻相同，最大绝对偏差分别约 0.0528 和 0.0131 meV/珠。两条轨迹的平均温度分别为 285.5 K 和 282.8 K。300 K 是预热目标温度。比较时关注两条短轨迹的总能量偏差，无需逐帧匹配单个粒子的位置。

## 另选 GPUMD 路线

有 CUDA 版 GPUMD 时，可进入 example 目录执行 `gpumd`。输入文件为 model.xyz 和 run.in，势文件在上一级。请查看 thermo.out 和 dump.xyz。此路线使用独立的速度初始化及恒温器，只提供输入模板，未在本次 CPU 环境实跑。Python 路线不依赖 GPUMD 可执行文件。

## 数据来源与引用

示例使用下方公开的训练权重，直接读取已映射的坐标。若要复现论文中的输运或相变计算，请另行核对相应计算使用的势文件、系综及采样时长。引用信息见 `CGNEP-MB-pol.bib`。

Ke Xu, Fuyin Yin, Yue Zhang, Ting Liang, Zherui Chen, Chao Zhang, Jibao Lu and Jianbin Xu. CGNEP-MB-pol: A Single-Site Coarse-Grained Machine Learning Potential for Water. Materials Genome Engineering Advances 4 (2026), e70083. https://doi.org/10.1002/mgea.70083

[作者发布的参数文件](https://github.com/Kick-H/NEP-water/tree/5a0c3ee405219191625205f83fe694fa42762a4f/CGNEP-MB-pol/CGNEP-training)
