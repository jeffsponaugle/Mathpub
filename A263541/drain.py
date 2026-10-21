CH1 = 2*10**11
ivl = {}; summed = set(); done = set()
for ln in open("master.log"):
    f = ln.split()
    if len(f) < 3: continue
    if f[1] == "ASSIGN": ivl[int(f[2])] = (int(f[2])*CH1, (int(f[2])+1)*CH1, f[0])
    elif f[1] == "ASSIGN2": ivl[int(f[2])] = (int(f[3]), int(f[4]), f[0])
    elif f[1] == "SUM": summed.add(int(f[3]))
    elif f[1] == "DONE": done.add(int(f[2]))
left = sum(1 for c, v in ivl.items() if v[2] in ("spark1", "spark2", "studio", "m5", "local") and (v[0] not in summed or c not in done) and not any(d for d in [] ))
print(left)
