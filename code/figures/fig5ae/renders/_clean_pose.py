# Vina pose / 受体 pdbqt 清洗 -> 标准 PDB
# 用法: python _clean_pose.py <in.pdbqt> <out.pdb> [--sort] [model_no]
#   默认: 取 MODEL 1(最佳构象), 删 Q 原子(ROOT/BRANCH/TORSDOF 等控制行不写), 适合配体
#   --sort: 按残基成组重排 —— 受体必加!
#          meeko 导出的受体原子是按原子类型排的(所有 C 在前、所有 O 在后...),
#          PyMOL 默认原子按残基连续, 不重排会把链切碎 -> 二级结构全丢、卡通成碎段
# 原子行原样保留(列不动), 仅调整行顺序; 链之间插 TER
import sys

src, dst = sys.argv[1], sys.argv[2]
do_sort = "--sort" in sys.argv
nums = [int(a) for a in sys.argv[3:] if a.isdigit()]
want = nums[0] if nums else 1

cur, in_model, out = 0, False, []
for line in open(src):
    rec = line[:6].strip()
    if rec == "MODEL":
        cur += 1
        in_model = True
        continue
    if rec == "ENDMDL":
        if in_model and cur >= want:
            break
        continue
    if not line.startswith(("ATOM", "HETATM")):
        continue
    if in_model and cur != want:
        continue
    t = line[77:79].strip()          # pdbqt 原子类型: C / A(芳香碳) / OA / NA / HD / Cl ...
    if t == "Q":                     # Q = 可旋转键电荷位点, 不是真实原子
        continue
    el = "C" if t == "A" else (t[:2] if len(t) > 1 and t[1].islower() else t[:1])
    # 71 列以后重写成标准 PDB: 71-76 留空(形式电荷位), 77-78 放元素符号
    # meeko 把部分电荷写在 71-76, PyMOL 读到后会把每个残基判成"不完整" -> 二级结构全丢
    out.append(line.rstrip("\r\n")[:70].ljust(76) + el.rjust(2))
if do_sort:
    def key(l):
        try:
            num = int(l[22:26])
        except ValueError:
            num = 0
        return (l[21], num, l[26])
    out.sort(key=key)         # 稳定排序, 残基内原子顺序不变
    grouped, last = [], None
    for l in out:
        ch = l[21]
        if last is not None and ch != last:
            grouped.append("TER")
        grouped.append(l)
        last = ch
    out = grouped + ["TER"]
with open(dst, "w", newline="\n") as f:
    f.write("\n".join(out) + "\nEND\n")
print("cleaned %s -> %s: %d atoms%s" % (src, dst, sum(1 for l in out if l.startswith(("ATOM", "HETATM"))),
                                        " (sorted by residue)" if do_sort else ""), flush=True)
