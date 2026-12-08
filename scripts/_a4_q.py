import io, json
rows = [json.loads(l) for l in io.open("notes/frontier_v2.jsonl", encoding="utf-8")]
rows = [r for r in rows if not r.get("timeout")]
# worst-margin recovery per t
for t in (0, 1):
    rec = [r for r in rows if r["t"] == t and r["recovered"]]
    rec.sort(key=lambda r: r["margin"])
    print("t=%d: %d recovered, worst margin %.1f at delta %.4f (m=%d)" % (
        t, len(rec), rec[0]["margin"], rec[0]["delta"], rec[0]["m"]))
    # seeds that recovered at the deepest delta
    deep = max(rec, key=lambda r: r["delta"])
    print("   deepest recovered: delta=%.4f margin=%.1f m=%d seed=%d" % (
        deep["delta"], deep["margin"], deep["m"], deep["seed"]))
