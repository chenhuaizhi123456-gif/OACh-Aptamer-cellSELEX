from collections import Counter

def calc_base_comp(fasta_path, out_csv):
    sequences = []
    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(">"):
                continue
            sequences.append(line.upper())

    if not sequences:
        raise ValueError("No sequences found in " + fasta_path)

    # 只保留长度 ≥40 nt 的序列
    MIN_LEN = 40
    original_n = len(sequences)
    sequences = [s for s in sequences if len(s) >= MIN_LEN]

    if not sequences:
        raise ValueError(f"No sequences with length ≥{MIN_LEN} in " + fasta_path)

    print(
        f"{fasta_path}: {original_n} seqs total, "
        f"{len(sequences)} seqs with length ≥{MIN_LEN}"
    )

    # 只计算前 40 个碱基的位置
    L = MIN_LEN
    n_seq = len(sequences)
    with open(out_csv, "w") as out:
        out.write("Position,A,C,G,T\n")
        for pos in range(L):  # 0..L-1
            col = [s[pos] for s in sequences]
            cnt = Counter(col)
            A = cnt.get("A", 0) / n_seq * 100
            C = cnt.get("C", 0) / n_seq * 100
            G = cnt.get("G", 0) / n_seq * 100
            T = cnt.get("T", 0) / n_seq * 100
            out.write(f"{pos+1},{A:.4f},{C:.4f},{G:.4f},{T:.4f}\n")

if __name__ == "__main__":
    # 文件名要和左边项目里的名字完全一致
    calc_base_comp("Round1_R1_36-44nt.fasta",  "R1_base_comp.csv")
    calc_base_comp("Round14_R1_36-44nt.fasta", "R14_base_comp.csv")
