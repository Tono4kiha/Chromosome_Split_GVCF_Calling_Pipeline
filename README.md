# BWA-GATK GVCF 自动化流程 | BWA-GATK GVCF Automated Pipeline

## 简介 | Introduction

本脚本用于全自动完成以下分析流程：  
This script automates the following analysis steps:

1. **BWA 比对**（使用 minibwa）并排序、标记重复  
   **BWA alignment** (using minibwa), sorting, and duplicate marking
2. **HaplotypeCaller 分组变异检测**，将参考基因组染色体分成多组并行提交  
   **Grouped variant calling with HaplotypeCaller**, splitting chromosomes into multiple parallel jobs
3. **合并 GVCF** 文件  
   **Merging GVCF** files

脚本会自动生成 BWA、HC 分组和合并任务脚本，并通过 SGE 集群调度器提交。  
The script automatically generates BWA, HC grouping, and merge task scripts, and submits them through the SGE cluster scheduler.

提交 BWA 后，后台 watcher 进程会监控任务完成状态，自动提交 HC 分组任务，并在全部分组完成后提交合并任务。用户可安全关闭终端。  
After submitting BWA, a background watcher process monitors job completion, automatically submits HC group tasks, and submits the merge task after all groups finish. You can safely close the terminal.

---

## 依赖软件 | Dependencies

- **fastp**：原始数据质控：<https://github.com/OpenGene/fastp/>  
  **fastp**: raw data quality control: <https://github.com/OpenGene/fastp/>
- **minibwa**：序列比对：<https://github.com/lh3/minibwa/>  
  **minibwa**: sequence alignment: <https://github.com/lh3/minibwa/>
- **samtools**：SAM/BAM 处理：<https://github.com/samtools/samtools/>  
  **samtools**: SAM/BAM processing: <https://github.com/samtools/samtools/>
- **GATK**：变异检测与 GVCF 合并，测试版本为 4.3.0.0：<https://github.com/broadinstitute/gatk/>  
  **GATK**: variant calling and GVCF merging, tested version 4.3.0.0: <https://github.com/broadinstitute/gatk/>
- **SGE 集群环境**：qsub、qstat 等命令可用（若并非任务调度系统，需要自行考虑任务投递分配、投递任务所需命令以及合并任务前后依赖关系）  
  **SGE cluster environment**: qsub, qstat, etc. available (if not using a job scheduler, you need to handle job submission, resource allocation, and dependencies between merge tasks yourself)

请确保以上软件已安装，并在脚本配置区正确设置路径。  
Please ensure the above software is installed and paths are correctly set in the configuration section.

---

## 使用方法 | Usage

### 1. 准备目录结构 | Prepare directory structure

```bash
mkdir -p workdir/subdir
cd workdir/subdir
# 将原始 fastq.gz （illumina双端测序文件）放入 subdir 目录
# Put raw fastq.gz (Illumina paired-end sequencing files) into subdir
```

建议每个群体放入一个独立的 subdir，便于区分和统计。  
It is recommended to place each population in an independent subdir for easier distinction and statistics.

### 2. 生成样本列表（请根据自己的文件名称进行合适的修改） | Generate sample list (modify according to your file names)

假设原始数据文件名格式为：`前缀--样本编号.R1.raw.fastq.gz` 和 `前缀--样本编号.R2.raw.fastq.gz`  
Assume raw file names follow: `prefix--sampleID.R1.raw.fastq.gz` and `prefix--sampleID.R2.raw.fastq.gz`

```bash
ls *.R1.raw.fastq.gz | sed -E 's/(.*--(C[0-9A-Z]+))\.R1\.raw\.fastq\.gz/\1\t\2/' > list
```

该命令生成两列：  
This command generates two columns:

- 第一列：完整文件名前缀（用于 fastq 文件名匹配）  
  Column 1: full file prefix (used to match fastq file names)
- 第二列：样本输出名（如 C001）  
  Column 2: sample output name (e.g., C001)

### 3. 生成每个样本的运行脚本 | Generate per-sample run scripts

将 `demo.call_bam_gvcf.sh`（本脚本模板）放到 subdir 目录，然后执行：  
Place `demo.call_bam_gvcf.sh` (the script template) into the subdir, then run:

```bash
while read ABCD EFGH; do
    sed -e "s/ABCD/${ABCD}/g" -e "s/EFGH/${EFGH}/g" demo.call_bam_gvcf.sh > ${EFGH}.sh
done < list
```

该操作会为每个样本生成一个独立的脚本（如 `C001.sh`），其中 `ABCD` 和 `EFGH` 已被替换为实际值。  
This creates an independent script for each sample (e.g., `C001.sh`), with `ABCD` and `EFGH` replaced by actual values.

### 4. 执行样本脚本 | Execute sample scripts

```bash
bash C001.sh
```

脚本会：  
The script will:

- 生成 BWA、HC 分组、合并等任务脚本  
  Generate BWA, HC grouping, and merge task scripts
- 提交 BWA 任务到集群  
  Submit the BWA job to the cluster
- 启动后台 watcher 监控任务状态  
  Start a background watcher to monitor job status

---

## 配置区修改 | Configuration

使用前必须编辑脚本开头的配置区：  
You must edit the configuration section at the top of the script before use:

| 变量 Variable | 说明 Description |
|------|------|
| `name` | fastq 文件名前缀（对应 list 第一列） / fastq file prefix (first column of list) |
| `fq_name` | 输出样本名（对应 list 第二列） / output sample name (second column of list) |
| `subdir` | 工作子目录名 / working subdirectory name |
| `suffix` | fastq 文件名后缀（例如 `R1.raw.fastq.gz`） / fastq file suffix (e.g., `R1.raw.fastq.gz`) |
| `ref_genome` | 参考基因组 fasta 路径 / reference genome fasta path |
| `QUEUE` | SGE 队列名 / SGE queue name |
| `PROJECT` | 项目账号（-P 参数） / project account (-P argument) |
| `BWA_CPU` / `BWA_MEM` | BWA 步骤的线程数和内存（GB） / threads and memory (GB) for BWA step |
| `HC_CPU` / `HC_MEM` | HaplotypeCaller 分组任务的线程数和内存 / threads and memory for HC group jobs |
| `MERGE_CPU` / `MERGE_MEM` | 合并步骤的线程数和内存 / threads and memory for merge step |
| `NUM_GROUPS` | HC 分组数量（染色体拆分数） / number of HC groups (chromosome splits) |
| `GATK` | GATK 可执行文件路径 / GATK executable path |
| `workdir` | 工作目录绝对路径 / absolute path to working directory |
| `fastp` | fastp 可执行文件路径 / fastp executable path |
| `samtools` | samtools 可执行文件路径 / samtools executable path |
| `minibwa` | minibwa（或 bwa）可执行文件路径 / minibwa (or bwa) executable path |

> **注意**：  
> **Notes**:
> - 参考基因组需要提前建立索引（`.fai` 文件），脚本会在运行 HC 前自动检查并生成 `.fai`。  
>   The reference genome must be indexed (`.fai` file) beforehand; the script will check and generate `.fai` before HC.
> - 如果使用 `minibwa`，首次运行前需手动执行 `minibwa index ${ref_genome}` 建立索引。  
>   If using `minibwa`, you need to manually run `minibwa index ${ref_genome}` before first use.
> - 请根据实际数据修改 fastp 命令中的输入文件名格式（如 `-i` 和 `-I` 参数），确保与原始数据命名一致。  
>   Modify the input file name format in the fastp command (e.g., `-i` and `-I`) according to your actual data.

---

## 输出目录结构 | Output Structure

运行后会生成以下目录和文件：  
After running, the following directories and files are created:

```
workdir/
└── subdir/
    ├── data.fq.clean/                 # fastp 质控后数据 / cleaned data after fastp
    ├── {样本名}.sort.markdup.bam      # 比对去重后的 BAM / aligned and deduplicated BAM
    ├── {样本名}.markdup.metrics       # 去重统计 / deduplication metrics
    └── {fq_name}/                     # GVCF 管线目录 / GVCF pipeline directory
        ├── scripts/                   # 生成的各类任务脚本 / generated task scripts
        ├── logs/                      # watcher.log 等日志 / logs such as watcher.log
        ├── intervals/                 # 染色体分组区间文件 / chromosome interval files
        ├── per_group/                 # 各分组 GVCF / per-group GVCFs
        ├── tmp/                       # 临时文件 / temporary files
        └── gvcf/                      # 最终合并的 GVCF（如 C001.g.vcf.gz） / final merged GVCF
```

---

## 任务监控 | Monitoring

BWA 任务提交后，脚本会输出 BWA Job ID 和 watcher 进程 PID。  
After BWA submission, the script outputs the BWA Job ID and watcher process PID.

可通过以下命令查看实时日志：  
View real-time logs with:

```bash
tail -f workdir/subdir/{fq_name}/logs/watcher.log
```

watcher 每 60 秒检查一次 BWA 任务状态，完成后自动提交 HC 分组任务和合并任务。  
The watcher checks BWA status every 60 seconds; once finished, it automatically submits HC group jobs and the merge job.

所有任务均通过 SGE 调度，可随时使用 `qstat` 查看队列。  
All jobs are scheduled via SGE; use `qstat` anytime to check the queue.

---

## 注意事项 | Notes

1. 本脚本基于 SGE 集群环境编写，如使用其他调度器（如 Slurm），需自行修改 qsub / qstat 相关命令。  
   This script is written for SGE; if using other schedulers (e.g., Slurm), modify qsub/qstat commands accordingly.
2. 请确保所有软件路径正确，GATK 版本统一。  
   Ensure all software paths are correct and GATK versions are consistent.
3. 若原始数据命名格式与示例不同，请先修改 fastp 命令或调整 `ls` / `sed` 命令生成 list 的方式。  
   If raw data naming differs from the example, adjust the fastp command or the `ls`/`sed` list generation.
4. 脚本使用 `minibwa`，若系统只有标准 bwa，可将 `minibwa` 替换为 `bwa`，并注意参数是否一致。  
   The script uses `minibwa`; if only standard bwa is available, replace `minibwa` with `bwa` and check parameter compatibility.
5. 合并步骤使用 `GatherVcfs`，适用于多个 GVCF 的合并，输出文件为 `${fq_name}.g.vcf.gz`。  
   The merge step uses `GatherVcfs` to combine multiple GVCFs, output file is `${fq_name}.g.vcf.gz`.
6. 如果某个分组失败，watcher 会检测并停止，请查看对应日志后重试。  
   If any group fails, the watcher detects it and stops; check the logs and retry.
7. 若参考基因组较大，`NUM_GROUPS` 建议设置为 10～20，避免单个任务时间过长。  
   For large reference genomes, set `NUM_GROUPS` to 10–20 to avoid overly long single jobs.

---

## Authors | 作者

The script sources are complex, and we thank the authors of some scripts in the corresponding directories.
If there are any omissions, please inform us in the issue.

The main creators include:

<table>
  <tr>
    <td>中文名</td>
    <td>Name</td>
    <td>E-mail</td>
    <td>Blog / Other</td>
  </tr>
  <tr>
    <td>李硕</td>
    <td>Biols0208</td>
    <td>lishuo6008@outlook.com</td>
    <td>https://bioinformls.com  https://www.researchgate.net/profile/Shuo_Li37</td>
  </tr>
  <tr>
    <td>靳展</td>
    <td>Tono4kiha</td>
    <td>1165777233@qq.com</td>
    <td>https://github.com/Tono4kiha</td>
  </tr>
</table>
