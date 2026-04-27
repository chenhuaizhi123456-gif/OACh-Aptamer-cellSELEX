import os
import math


def calc_H_and_GC(fasta_path: str):
    """
     collapse  fasta ：
    - Shannon  H（ reads ）
    - GC （）

    ： >rank-count   ： >1-748026
    """
    total_reads = 0          #  reads （sum of counts）
    seq_counts = []          #  count， H
    gc_bases = 0             #  G+C （ count ）
    total_bases = 0          # （ count ）

    with open(fasta_path, encoding="utf-8") as f:
        current_count = None
        for line in f:
            line = line.strip()
            if not line:
                continue

            if line.startswith(">"):
 # ">1-748026"
                header_main = line[1:].split()[0]       #  ">"
                count_str = header_main.split("-")[-1]  # ：748026
                try:
                    current_count = int(count_str)
                except ValueError:
 # header
                    current_count = None
            else:
 # 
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

 # Shannon H
    H = 0.0
    for c in seq_counts:
        p = c / total_reads
        H -= p * math.log2(p)

 # GC%
    GC_pct = gc_bases / total_bases * 100 if total_bases > 0 else 0.0

    return H, GC_pct


if __name__ == "__main__":
 # fasta 
    base_dir = os.path.dirname(__file__)

 # !!! Project !!!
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

 # 
        if not os.path.exists(path):
            print(f"# WARNING: file not found -> {path}")
            continue

        H, GC = calc_H_and_GC(path)
        print(f"{label},{H:.4f},{GC:.2f}")


