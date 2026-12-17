import pandas as pd, numpy as np, itertools

cols = ["pos","ref","alt","Altai","Vindija33.19","Chagyrskaya8","GoyetQ56_1","Mez1",
        "Denisova","Denisova17","Denisova25","panTro4","panPan1.1","gorGor3"]
df = pd.read_csv("arch_window.tsv", sep="\t", names=cols)

def dos(gt):                      # genotype string -> 0/1/2 alt dosage, NaN if missing
    if not isinstance(gt,str) or "." in gt: return np.nan
    return sum(int(a) for a in gt.replace("|","/").split("/"))

arch = ["Altai","Vindija33.19","Chagyrskaya8","GoyetQ56_1","Mez1",
        "Denisova","Denisova17","Denisova25"]
D = df[arch].applymap(dos)

# pairwise allele-sharing distance on sites called in both
out = pd.DataFrame(index=arch, columns=arch, dtype=float)
for a,b in itertools.combinations_with_replacement(arch,2):
    m = D[a].notna() & D[b].notna()
    d = np.abs(D.loc[m,a]-D.loc[m,b]).mean()/2 if m.sum()>500 else np.nan
    out.loc[a,b] = out.loc[b,a] = d
print(D.notna().sum())            # usable sites per genome
print(out.round(3))
