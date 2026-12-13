# Build full_array.html from page_template.html and columns30.txt (from ./full_array 30 columns30.txt).
import json

layers = {}
for line in open("columns30.txt"):
    parts = line.split()
    n, c, mn, size, orange = map(int, parts[:5])
    greens = [int(g) for g in parts[5].split(",")] if len(parts) > 5 else []
    layers.setdefault(n, []).append([mn, size, orange, greens])

data = json.dumps([layers[n] for n in sorted(layers)], separators=(",", ":"))
html = open("page_template.html").read().replace("/*DATA*/", data)
open("full_array.html", "w").write(html)
print(f"wrote full_array.html ({len(html):,} bytes)")
