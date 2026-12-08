# GlycoRNA-MF

## 运行

在 64 位 Windows（x64）上完整解压压缩包，保持 `GlycoRNA-MF.exe`、`application` 与 `runtime` 位于同一目录，然后双击 `GlycoRNA-MF.exe`。

软件读取 mzML 质谱文件。可选择内置库或导入符合软件格式要求的自定义库，在界面中设置分析模式及参数后运行分析。结果、色谱图和项目文件可从软件界面导出。

压缩包中的 `runtime` 为随程序提供的运行环境；请勿单独移动或删除。第三方组件许可保存在相应运行环境目录中。

## 首次分析

1. 打开一个或多个 `.mzML` 文件，选择对应的分子模式和 DDA 或 DIA 采集方式。
2. Glycan 模式可选择内置糖库，RNA 模式可使用内置核苷库。Glyco-nucleoside 模式可导入本包根目录的 `Glyco-nucleoside_CombinedLibrary_plus_acp3U-GlcNAc.csv`（696 条）。另附的 `Glyco-nucleoside_Input_Template.csv` 是自建糖核苷库的空模板，保留五列表头及列顺序，填入条目后再导入。
3. 确认方法参数后运行分析，从结果界面导出最终表和丰度表。多文件任务可在输出目录的 `Batch_Status.csv` 中查看每个样本的成功或失败状态。

若双击后无法打开，先确认已将整个 ZIP 解压，再查看程序所在目录或当前用户本地应用数据目录中的 `GlycoRNA-MF_startup.log`。

## 开发者入口

| 要跟踪的操作 | 代码入口 |
| --- | --- |
| 启动桌面或后台任务 | `application/app.py`。桌面创建 `MainWindow`，`--worker` 启动分析，RNA 指认和定量子进程使用 `--rna-stage`。 |
| 查看新方法的默认参数 | `application/glycanextract/gui/defaults.py`。方法设置和显示设置分别创建，每个窗口各自持有。 |
| 点击运行 | `gui/confirmed_gui.py` 的 `_commit_analysis_settings` 提交界面参数，`gui/batch_ui.py` 的 `_run_input_queue` 准备输入，`gui/job_controller.py` 启动进程。以下路径均相对于 `application/glycanextract/`。 |
| 跟踪分析 | `core/gui_worker.py` 分派分析。Glycan 调用 `core/pipeline.py`，RNA 分阶段入口在 `gui/desktop_jobs.py`，糖核苷扫描归属在 `core/glyconuc_attribution.py`。 |
| 回读候选、筛选和导出 | `core/candidate_io.py` 读取原生候选，`gui/score_selection.py` 定义评分比较。桌面导出从 `gui/confirmed_gui.py` 进入，后台导出从 `gui/batch_worker.py` 进入。两者调用对应模式的最终表和丰度函数。 |
| 单独调用处理步骤 | `modules/` 包含已有命令行入口。 |

维护定量代码时，需同时查看 `core/execution_adapter.py`。其中部分优化按源码中的变量与循环结构安装。改动时应对照同一输入的候选 ID、扫描、原始评分、RT、Peak Area、Volume 与最终丰度。
