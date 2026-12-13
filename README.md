# fault-builter
FaultBuilder 2.0 中文版 — 三维断层交互式建模平台

启动（Ubuntu）：
  source ~/mirror-env/bin/activate
  python -m pip install numpy scipy matplotlib gmsh pillow
  python fault_builder.py
若缺少 Tk 或中文字体：
  sudo apt install python3-tk fonts-noto-cjk
Tk 必须与当前 Python 解释器版本匹配。
无图形窗口时可执行 python fault_builder.py --self-test 检查几何核心。

操作说明：
1. 选择 F2 主断层或 F1 次级断层，分别调整参数。
2. 原始 / 手绘剖面模式保留原始曲线；地质参数建模模式通过倾向宽度、浅深部倾角和弯曲指数生成铲式剖面。切换模式会改变剖面。
3. 顶部位置、埋深、走向长度和旋转参数在两种模式均有效。旋转中心为顶部边线中点，走向旋转零度对应 +Y，正角为绕 +Z 的数学正向旋转。
4. 点击绘制断层，在 XZ 剖面从左向右点击或拖动，再点击应用剖面。要求剖面为单值 Z(X)，位于 Z=0 以下；应用时重置旋转角。
5. 导入剖面图后分别标定水平和垂直坐标。建议先裁剪到实际剖面区域。
6. 保存模型 / 打开模型使用 JSON，保留原版数据结构，不保存背景图片。
7. 生成网格：选择新的空文件夹，输入断层及远场目标网格尺寸（m）。独立子进程生成 BREP、MSH 2.2，并记录 gmsh.log；检查 CAD 最短距离及每个断层三角形连接两个四面体的条件。物理标签 101、103、105 及体标签 1 不变。
8. 使用已有 PUMGen 转换 mesh.msh，然后配置 SeisSol。改变几何后应重新检查成核区。

限制：界面间距为采样近似值；网格生成前另行检查 CAD 距离。每条断层仍由 20 个平面分片构成，仅支持两条不相交的埋藏断层。网格收敛性及物理参数需另行验证。Gmsh 原生日志、系统文件对话框和部分第三方提示可能仍为英文。旧版滑块程序 legacy_viewer.py 的 JSON 格式不同，不可直接导入新版。
