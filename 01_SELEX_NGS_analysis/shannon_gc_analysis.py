import os
import math


def calc_H_and_GC(fasta_path: str):
    """
    从 collapse 之后的 fasta 里计算：
    - Shannon 多样性 H（按 reads 频率）
    - GC 百分比（按碱基数量加权）

    假设头格式为： >rank-count   例如： >1-748026
    """
    total_reads = 0          # 所有 reads 总数（sum of counts）
    seq_counts = []          # 每条唯一序列的 count，用来算 H
    gc_bases = 0             # 所有 G+C 碱基数（按 count 加权）
    total_bases = 0          # 所有碱基总数（按 count 加权）

    with open(fasta_path, encoding="utf-8") as f:
        current_count = None
        for line in f:
            line = line.strip()
            if not line:
                continue

            if line.startswith(">"):
                # 例如：">1-748026"
                header_main = line[1:].split()[0]       # 去掉 ">"
                count_str = header_main.split("-")[-1]  # 取最后一段：748026
                try:
                    current_count = int(count_str)
                except ValueError:
                    # 万一有奇怪 header，直接跳过
                    current_count = None
            else:
                # 序列行
                if current_count is None:
                    continue

                seq = line.upper()
                c = current_count

                seq_counts.append(c)

                total_reads += c
                gc_here = seq.count("G") + seq.count("C")
                gc_bases += gc_here * c
                total_bases += len(seq) * c

    if total_reads == 0:
        raise ValueError(f"No reads found in {fasta_path}")

    # 计算 Shannon H
    H = 0.0
    for c in seq_counts:
        p = c / total_reads
        H -= p * math.log2(p)

    # 计算 GC%
    GC_pct = gc_bases / total_bases * 100 if total_bases > 0 else 0.0

    return H, GC_pct


if __name__ == "__main__":
    # 当前脚本所在目录（就是你这些 fasta 的目录）
    base_dir = os.path.dirname(__file__)

    # !!! 文件名和左侧 Project 里的名字必须一模一样 !!!
    files = [
        ("R1",  "Round1_R1_36_44nt_collapse.fasta"),
        ("R4",  "Round4_R1_36_44nt_collapse.fasta"),
        ("R6",  "Round6_R1_36_44nt_collapse.fasta"),
        ("R8",  "Round8_R1_36_44nt_collapse.fasta"),
        ("R10", "Round10_R1_36_44nt_collapse.fasta"),
        ("R12", "Round12_R1_36_44nt_collapse.fasta"),
        ("R14", "Round14_R1_36_44nt_collapse.fasta"),
    ]

    print("Round,H,GC%")
    for label, fname in files:
        path = os.path.join(base_dir, fname)

        # 小检查：如果文件真的不存在，先打印提示，不要直接崩
        if not os.path.exists(path):
            print(f"# WARNING: file not found -> {path}")
            continue

        H, GC = calc_H_and_GC(path)
        print(f"{label},{H:.4f},{GC:.2f}")


