#!/bin/bash
# ================================================================================================================================================================||
# 全自动 BWA比对 → HaplotypeCaller 分组 → 合并 GVCF                                                                                                               ||
##!1.使用方法请注意根据不同的文件可能采取不同的脚本生成方式,首先建立workdir,随后建立workdir/subdir(把原始数据放进去,把一个群体放到一个subdir中好做区分和统计)     ||
##!2.随后进入subdir                                                                                                                                               ||
##!3.输入ls *.R1.raw.fastq.gz | sed -E 's/(.*--(C[0-9A-Z]+))\.R1\.raw\.fastq\.gz/\1\t\2/' > list                                                                  ||
##!4.再输入while read ABCD EFGH; do sed -e "s/ABCD/${ABCD}/g" -e "s/EFGH/${EFGH}/g" demo.call_bam_gvcf.sh > ${EFGH}.sh; done < list                               ||
##!5.随后输入bash EFGH.sh即可                                                                                                                                     ||
##!6.自己按照要求在配置区修改配置即可,另外本脚本根据个人使用习惯以及集群投递任务需求(SGE调度管理器)内置了投递资源数以及任务提交项目账号,自己使用时也请进行修改    ||
##!7.软件如果有变动请自行更改,确保GATK版本统一                                                                                                                    ||
##!8.参考基因组需第一次建立索引,以及前期的处理本脚本不涉及,本脚本只处理call gvcf,另外注意bwa和minibwa的软件参数,以及索引文件需求不一,请视自己情况而定             ||
#工作流：                                                                                                                                                         ||
#   1. 生成所有脚本                                                                                                                                               ||
#   2. 提交 BWA                                                                                                                                                   ||
#   3. 后台 watcher 自动轮询，BWA 完成后提交 HC + 合并                                                                                                            ||
#   4. 用户可关终端走人                                                                                                                                           ||
# ================================================================================================================================================================||
set -euo pipefail

# =========================== [配置区] ===========================

# ----- 样本信息 -----
name="ABCD"                                              # fastq 文件名前缀（R1/R2）
fq_name="EFGH"                                           # 输出样本名 & GVCF 子目录名
subdir=""                                       # 工作子目录名
suffix_1=
suffix_2=                                           #fastq文件名后缀
# ----- 参考基因组 -----
ref_genome=""

# ----- 集群参数 -----
QUEUE=""                                     # 投递队列
PROJECT=""                                 # 项目账号 (-P)

# ----- BWA 比对资源 -----
BWA_CPU=5                                                # BWA 线程数
BWA_MEM=10                                               # BWA 内存 (GB)

# ----- HaplotypeCaller 资源（每个分组任务）-----
HC_CPU=5                                                 # HC 线程数
HC_MEM=10                                                # HC 内存 (GB)

# ----- 合并资源 -----
MERGE_CPU=1                                              # 合并线程数
MERGE_MEM=20                                             # 合并内存 (GB)

# ----- 染色体分组 -----
NUM_GROUPS=10                                            # HC 拆分组数

# ===============================================================

# ----- 路径（自动派生）-----
GATK=
workdir=
fastp=
samtools=
minibwa=
# BWA 输出层（data.fq.clean/ + BAM 放在这里）
base="${workdir}/${subdir}"

# GVCF 管线层（scripts/logs/intervals/tmp/per_group/gvcf 放在这里）
gvcf_dir="${base}/${fq_name}"

# BAM 路径
BAM="${base}/${fq_name}.sort.markdup.bam"

# GVCF 输出子目录
scriptdir="${gvcf_dir}/scripts"
logdir="${gvcf_dir}/logs"
intervaldir="${gvcf_dir}/intervals"
gvcf_outdir="${gvcf_dir}/gvcf"
TMP="${gvcf_dir}/tmp"
watcher_log="${logdir}/watcher.log"

mkdir -p "${base}/data.fq.clean" "${scriptdir}" "${logdir}" "${intervaldir}" \
         "${gvcf_dir}/per_group" "${gvcf_outdir}" "${TMP}"

# =========================== [工具函数] ===========================

qs() {
    local num_proc=$1 mem_gb=$2 script=$3
    qsub -cwd -l vf=${mem_gb}G -binding linear:${num_proc} \
         -q "${QUEUE}" -P "${PROJECT}" \
         -l num_proc=${num_proc} "${script}"
}

parse_job_id() {
    echo "$1" | grep -oP 'Your job \K[0-9]+'
}

# ======================================================================
#  阶段 1：生成 BWA 脚本
# ======================================================================

cat > "${scriptdir}/${fq_name}.bwa.sh" << BWAEOF
#!/bin/bash
set -euo pipefail

echo "========== minibwa 比对开始：${fq_name} =========="
echo "开始时间: \$(date)"

echo "--- Step 1/5: fastp 质控 ---"
${fastp} \
    -i ./${name}.${suffix_1} \
    -o ./data.fq.clean/${fq_name}_1.fq.gz \
    -I ./${name}.${suffix_2} \
    -O ./data.fq.clean/${fq_name}_2.fq.gz

echo "--- Step 2/5: minibwa map + sort ---"
# 注意：minibwa 索引只需建一次，首次运行取消下面这行的注释
 ${minibwa} index ${ref_genome}
 ${minibwa} map \
    -t ${BWA_CPU} \
    -R "@RG\\tID:${name}\\tSM:${name}\\tLB:WGS\\tPL:Illumina" \
    ${ref_genome} \
    ./data.fq.clean/${fq_name}_1.fq.gz \
    ./data.fq.clean/${fq_name}_2.fq.gz \
| ${samtools} view -@ ${BWA_CPU} -bS - \
| ${samtools} sort -@ ${BWA_CPU} -m 1G \
    -T ${name} -o ${fq_name}.sort.bam

rm -f ./data.fq.clean/${fq_name}_1.fq.gz ./data.fq.clean/${fq_name}_2.fq.gz

echo "--- Step 3/5: sort BAM index ---"
${samtools} index ${fq_name}.sort.bam

echo "--- Step 4/5: MarkDuplicates (picard) ---"
${GATK} \
    --java-options "-Xmx8G -XX:+UseSerialGC" \
    MarkDuplicates \
    -I ${fq_name}.sort.bam \
    -O ${fq_name}.sort.markdup.bam \
    -M ${fq_name}.markdup.metrics \
    --VALIDATION_STRINGENCY SILENT \
    2> ${fq_name}.markdup.log \
&& rm -f ${fq_name}.sort.bam

echo "--- Step 5/5: markdup BAM index ---"
/dellfsqd2/ST_OCEAN/USER/c-miaochunlong/miniforge3/envs/telogator2/bin/samtools index ${fq_name}.sort.markdup.bam

echo "========== minibwa 比对完成：${fq_name} =========="
echo "结束时间: \$(date)"
BWAEOF

chmod +x "${scriptdir}/${fq_name}.bwa.sh"
echo "[OK] BWA 脚本 → ${scriptdir}/${fq_name}.bwa.sh"

# ======================================================================
#  阶段 2：生成 HC 分组脚本 + 合并脚本 + 本地提交脚本
# ======================================================================

if [ ! -f "${ref_genome}.fai" ]; then
    echo "生成参考基因组索引..."
    samtools faidx "${ref_genome}"
fi

chr_list=($(cut -f1 "${ref_genome}.fai"))
total_chr=${#chr_list[@]}

if [ "${NUM_GROUPS}" -gt "${total_chr}" ]; then
    NUM_GROUPS=${total_chr}
fi

per_group=$((total_chr / NUM_GROUPS))
remainder=$((total_chr % NUM_GROUPS))
idx=0

echo "染色体总数: ${total_chr} → ${NUM_GROUPS} 组"

for ((g=1; g<=NUM_GROUPS; g++)); do
    [ ${g} -le ${remainder} ] && count=$((per_group + 1)) || count=${per_group}

    interval_file="${intervaldir}/group_${g}.list"
    > "${interval_file}"
    group_chrs=()
    for ((c=0; c<count; c++)); do
        echo "${chr_list[${idx}]}" >> "${interval_file}"
        group_chrs+=("${chr_list[${idx}]}")
        idx=$((idx + 1))
    done

    script_file="${scriptdir}/HC_group_${g}.sh"
    cat > "${script_file}" << SCRIPT_EOF
#!/bin/bash
set -euo pipefail

final_vcf="${gvcf_dir}/per_group/${fq_name}.group_${g}.g.vcf.gz"
tmp_vcf="\${final_vcf}.tmp_\$\$.gz"

echo "===== 第 ${g}/${NUM_GROUPS} 组 HC ====="
echo "染色体: ${group_chrs[*]}"
echo "开始时间: \$(date)"

${GATK} --java-options "-XX:+UseSerialGC -Xmx${HC_MEM}g" \\
    HaplotypeCaller \\
    -R ${ref_genome} \\
    -I ${BAM} \\
    -L ${interval_file} \\
    -O "\${tmp_vcf}" \\
    -ERC GVCF \\
    --tmp-dir ${TMP} \\
    --native-pair-hmm-threads ${HC_CPU} \\
|| { echo "第 ${g} 组失败！" >&2; rm -f "\${tmp_vcf}"; exit 1; }

mv "\${tmp_vcf}" "\${final_vcf}"
${GATK} IndexFeatureFile -I "\${final_vcf}"
echo "第 ${g} 组完成: \$(date)"
SCRIPT_EOF

    chmod +x "${script_file}"
done

# ---- 合并脚本 ----
merge_script="${scriptdir}/HC_merge.sh"
cat > "${merge_script}" << MERGE_EOF
#!/bin/bash
set -euo pipefail

echo "========== 合并开始 =========="
echo "开始时间: \$(date)"

${GATK} --java-options "-Xmx${MERGE_MEM}g" GatherVcfs \\
$(for ((g=1; g<=NUM_GROUPS; g++)); do
    echo "    -I ${gvcf_dir}/per_group/${fq_name}.group_${g}.g.vcf.gz \\"
done)
    -O ${gvcf_outdir}/${fq_name}.g.vcf.gz

${GATK} IndexFeatureFile -I ${gvcf_outdir}/${fq_name}.g.vcf.gz
echo "========== 合并完成: \$(date) =========="
MERGE_EOF

chmod +x "${merge_script}"

# ---- 本地提交脚本（由 watcher 在 BWA 完成后执行）----
submit_all="${scriptdir}/submit_all.sh"
cat > "${submit_all}" << SUBMITEOF
#!/bin/bash
set -euo pipefail
cd '${base}/${fq_name}/scripts/'
echo "[Watcher] BWA 已完成，开始提交 HC 分组任务..."

job_ids=()
for g in \$(seq 1 ${NUM_GROUPS}); do
    echo -n "  组 \${g} → "
    out=\$(qsub -cwd -l vf=${HC_MEM}G -binding linear:${HC_CPU} \\
         -q "${QUEUE}" -P "${PROJECT}" \\
         -l num_proc=${HC_CPU} \\
         "${scriptdir}/HC_group_\${g}.sh")
    jid=\$(echo "\$out" | grep -oP 'Your job \K[0-9]+')
    if [ -z "\${jid}" ]; then
        echo "失败: \$out" >&2
        exit 1
    fi
    echo "Job ID: \${jid}"
    job_ids+=("\${jid}")
done

hold_list=\$(IFS=,; echo "\${job_ids[*]}")
echo ""
echo "[Watcher] 全部 HC 已提交: \${hold_list}"
echo "[Watcher] 提交合并任务..."

merge_out=\$(qsub -cwd -l vf=${MERGE_MEM}G -binding linear:${MERGE_CPU} \\
            -q "${QUEUE}" -P "${PROJECT}" \\
            -l num_proc=${MERGE_CPU} \\
            -hold_jid "\${hold_list}" \\
            "${merge_script}")
merge_jid=\$(echo "\$merge_out" | grep -oP 'Your job \K[0-9]+')
echo "[Watcher] Merge Job ID: \${merge_jid}"
echo "[Watcher] 全部提交完成"
SUBMITEOF

chmod +x "${submit_all}"
echo "[OK] 所有脚本生成完毕"

# ======================================================================
#  阶段 3：提交 BWA + 后台 watcher 轮询
# ======================================================================

echo ""
echo "========================================"
echo "  提交 BWA  (${BWA_CPU} 核 / ${BWA_MEM}G)"
echo "========================================"

bwa_out=$(qs ${BWA_CPU} ${BWA_MEM} "${scriptdir}/${fq_name}.bwa.sh")
bwa_jid=$(parse_job_id "${bwa_out}")
if [ -z "${bwa_jid}" ]; then
    echo "BWA 提交失败: ${bwa_out}"
    exit 1
fi
echo "BWA Job ID: ${bwa_jid}"

# ---- 后台 watcher ----
nohup bash -c "
echo \"[Watcher] 开始监控 BWA (#${bwa_jid}), 每 60 秒检查一次\"
echo \"[Watcher] 开始时间: \$(date)\"
while qstat -j ${bwa_jid} &>/dev/null; do
    sleep 60
done
echo \"[Watcher] BWA 已完成, 时间: \$(date)\"
bash ${submit_all}
echo \"[Watcher] 退出, 时间: \$(date)\"
" > "${watcher_log}" 2>&1 &

watcher_pid=$!

echo ""
echo "========================================"
echo "  全部已提交，后台运行中"
echo "========================================"
echo ""
echo "  目录结构:"
echo "    ${base}/"
echo "      ├── data.fq.clean/"
echo "      ├── ${fq_name}.sort.markdup.bam"
echo "      └── ${fq_name}/"
echo "            ├── scripts/"
echo "            ├── logs/        (watcher.log)"
echo "            ├── intervals/"
echo "            ├── per_group/"
echo "            ├── tmp/"
echo "            └── gvcf/       (EFGH.g.vcf.gz)"
echo ""
echo "  BWA       Job ID: ${bwa_jid}"
echo "  Watcher   PID:   ${watcher_pid}"
echo "  日志:     tail -f ${watcher_log}"
echo ""
echo "  (可安全关闭终端)"
echo "========================================"
