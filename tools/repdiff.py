"""Compare the Python converter's report (JSON) with the Rust converter's
(its `convert` output, the report then a 'Wrote' line).
python -I tools/repdiff.py py.report.json rs.out"""
import json
import sys

a = json.load(open(sys.argv[1], encoding="utf-8"))
t = open(sys.argv[2], encoding="utf-8").read()
b = json.loads(t[:t.index("\nWrote")])
bad = 0
for k in dict.fromkeys(list(a) + list(b)):
    if k == "out_path" or a.get(k) == b.get(k):
        continue
    bad += 1
    print("report differs:", k)
    x, y = a.get(k), b.get(k)
    if isinstance(x, list) and isinstance(y, list):
        for i, (p, q) in enumerate(zip(x, y)):
            if p != q:
                print(f"   [{i}] py: {str(p)[:400]}\n   [{i}] rs: {str(q)[:400]}")
                break
        if len(x) != len(y):
            print(f"   length py {len(x)}, rs {len(y)}")
    else:
        print(f"   py: {str(x)[:400]}\n   rs: {str(y)[:400]}")
if [k for k in a if k != "out_path"] != [k for k in b if k != "out_path"]:
    bad += 1
    print("report keys in another order")
print("report same" if not bad else f"report: {bad} difference(s)")
sys.exit(1 if bad else 0)
