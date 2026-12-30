#!/bin/sh
# shellcheck disable=SC2086  # $L is split on purpose (super -I options)
# usage: sh validation/hotspots/validate.sh   (exit 1 on a difference; about 20 s)
# Needs: super with packages on the PATH or $SUPER; python3.  R is not needed: its values are in expected-r.jsonl
# (reference.R writes it).
# spatial.hex_cell_xy, spatial.weights_hex, spatial.p_adjust and spatial.gi_star_perm:
#   - hex_cell_xy against the nearest centre found by Python among the hexagons around the point, 3,000 points in
#     Lambert at three sizes; and hex_cell against hex_cell_xy of the same point projected by spatial.transform;
#   - weights_hex at K 1 to 4 against the pairs of hexagons whose centres are within K columns (Python, on the test
#     grid and on scattered hexagons), and at K 1 against weights_contig on the outlines of the hexagons;
#   - p_adjust against R's p.adjust (BH, fdr, holm), every value equal;
#   - gi_star_perm against R applying localG_perm's statistic to the package's draws (within a relative 1e-9), its g
#     against gi_star's, and against spdep's localG_perm with R's generator (Monte Carlo error) on the binary
#     weights: with the weights 1/19 of h2w, sums of the same values in another order differ in the last bits, and
#     spdep, which compares exactly, splits those ties by chance (up to 8 sd on p_folded; the exact test covers h2w);
#   - edge cases, against expected-edge.sup, and the same output twice for the same seed.
set -eu
cd "$(dirname "$0")/../.."
S=${SUPER:-super}
V=validation/hotspots
L="-I validation/import.spq"
T=${HOT_WORK:-$(mktemp -d)}; [ -n "${HOT_WORK:-}" ] || trap 'rm -rf "$T"' EXIT; mkdir -p "$T"
failed=0
report() { r=$1; shift; if [ "$r" = ok ]; then echo "ok      $*"; else echo "FAILED  $*"; failed=1; fi; }

# ---------------------------------------------------------------- hex_cell_xy
python3 -I - "$T" <<'EOF'
import json, math, random, sys
r = random.Random(7)
with open(sys.argv[1] + "/xy.jsonl", "w") as f, open(sys.argv[1] + "/xy-exp.jsonl", "w") as e:
    for k in range(3000):
        s = [0.04, 1.0, 25.0][k % 3]
        x, y = r.uniform(-900000.0, 900000.0), r.uniform(100000.0, 2100000.0)
        a = math.sqrt(s * 2000000.0 / (3.0 * math.sqrt(3.0))); w = a * math.sqrt(3.0); h = 1.5 * a
        best = None
        r0 = math.floor(y / h)
        for rr in range(r0 - 2, r0 + 3):
            sh = w / 2.0 if rr % 2 else 0.0
            c0 = math.floor((x - sh) / w)
            for c in range(c0 - 2, c0 + 3):
                d = (x - (c * w + sh)) ** 2 + (y - rr * h) ** 2
                if best is None or d < best[0]:
                    best = (d, c, rr)
        f.write(json.dumps({"k": k, "x": x, "y": y, "s": s}) + "\n")
        e.write(json.dumps({"k": k, "c": best[1], "r": best[2]}) + "\n")
EOF
$S $L -j -c "values {k, h:spatial.hex_cell_xy(x, y, s)} | values {k, c:h.c, r:h.r, id:h.id, ok:h.id == f'{h.c}_{h.r}'}" "$T/xy.jsonl" > "$T/xy-ours.jsonl"
python3 -I - "$T" <<'EOF' > "$T/r.txt"
import json, sys
e = {j["k"]: (j["c"], j["r"]) for j in map(json.loads, open(sys.argv[1] + "/xy-exp.jsonl"))}
o = {j["k"]: (j["c"], j["r"]) for j in map(json.loads, open(sys.argv[1] + "/xy-ours.jsonl")) if j["ok"]}
bad = sum(1 for k in e if o.get(k) != e[k])
print("ok" if bad == 0 and len(o) == len(e) else "bad", f"hex_cell_xy: {len(e)} points, {bad} in another hexagon than the nearest centre")
EOF
report $(cat "$T/r.txt")
python3 -I -c "
for k in range(9700):
    print('{\"lon\":%r,\"lat\":%r,\"s\":%r}' % (-79.0 + (k % 97) * 0.2, 45.0 + (k // 97) * 0.15, [0.04, 1.0, 25.0][k % 3]))" > "$T/ll.jsonl"
$S $L -f line -c "values {a:spatial.hex_cell(lon, lat, s), p:spatial.transform(spatial.point(lon, lat), 4326, 32198).coordinates, s}
  | values {a, b:spatial.hex_cell_xy(p[0], p[1], s)}
  | aggregate n:=count(), bad:=count() filter (a != b)
  | values f'{bad == 0 ? \"ok\" : \"bad\"} hex_cell = hex_cell_xy of spatial.transform: {n} points, {bad} different'" "$T/ll.jsonl" > "$T/r.txt"
report $(cat "$T/r.txt")

# ---------------------------------------------------------------- weights_hex
python3 -I - "$T" "$V/hex.jsonl" <<'EOF'
import json, math, random, sys
t = sys.argv[1]
grid = [(j["id"], j["c"], j["r"]) for j in map(json.loads, open(sys.argv[2]))]
r = random.Random(11)
cells = sorted({(r.randint(-30, 30), r.randint(-30, 30)) for _ in range(900)})
scat = [(f"{c}_{rr}", c, rr) for c, rr in cells]
def centre(c, rr):
    return (c * math.sqrt(3) + (math.sqrt(3) / 2 if rr % 2 else 0.0), 1.5 * rr)
with open(t + "/scat.jsonl", "w") as f:
    for i, c, rr in scat:
        f.write(json.dumps({"id": i, "c": c, "r": rr}) + "\n")
with open(t + "/w-exp.txt", "w") as f:
    for name, hs in (("grid", grid), ("scat", scat)):
        for k in (1, 2, 3, 4):
            for i, ci, ri in hs:
                xi, yi = centre(ci, ri)
                for j, cj, rj in hs:
                    xj, yj = centre(cj, rj)
                    if i != j and math.hypot(xi - xj, yi - yj) <= k * math.sqrt(3) + 1e-9:
                        f.write(f"{name} {k} {i} {j}\n")
EOF
for k in 1 2 3 4; do
  $S $L -f line -c "values {id, c, r} | spatial.weights_hex 'w', $k | values f'grid $k {i} {j}'" "$V/hex.jsonl"
  $S $L -f line -c "spatial.weights_hex 'w', $k | values f'scat $k {i} {j}'" "$T/scat.jsonl"
done > "$T/w-ours.txt"
sort "$T/w-exp.txt" > "$T/a"; sort "$T/w-ours.txt" > "$T/b"
if cmp -s "$T/a" "$T/b"; then report ok "weights_hex: K 1 to 4, $(wc -l < "$T/a" | tr -d ' ') pairs, the same as by the distance between centres"
else report bad "weights_hex: $(comm -3 "$T/a" "$T/b" | wc -l | tr -d ' ') pairs differ from those by the distance between centres"; fi
# the database of the statistics, and K 1 against queen contiguity
$S db init -q "$T/lake" > /dev/null
$S db create -attach "$T/lake" -q -orderby wid geo_weights
$S db create -attach "$T/lake" -q -orderby id hex
$S db -attach "$T/lake" load -q -use hex "$V/hex.jsonl"
$S db -attach "$T/lake" $L -o /dev/null -c "from hex | values {id, c, r} | spatial.weights_hex 'h1', 1 | load geo_weights"
$S db -attach "$T/lake" $L -o /dev/null -c "from hex | values {id, c, r} | spatial.weights_hex 'h2', 2 | load geo_weights"
$S db -attach "$T/lake" $L -o /dev/null -c "from hex | fork (values {id, c, r} | spatial.weights_hex 'h2w', 2) (values {id} | spatial.weights_self 'h2w') | spatial.weights_row | load geo_weights"
$S db -attach "$T/lake" $L -o /dev/null -c "from hex | values {id, geometry:spatial.hex_polygon(c, r, 1.0)} | spatial.weights_contig 'q', true | load geo_weights"
$S db -attach "$T/lake" -f line -c "from geo_weights | where wid == 'q' | values f'{i} {j}'" | sort > "$T/a"
$S db -attach "$T/lake" -f line -c "from geo_weights | where wid == 'h1' | values f'{i} {j}'" | sort > "$T/b"
if cmp -s "$T/a" "$T/b"; then report ok "weights_hex: K 1 = weights_contig (queen) on the outlines, $(wc -l < "$T/a" | tr -d ' ') pairs"
else report bad "weights_hex: K 1 and weights_contig differ"; fi
# the pairs R counts (with each unit itself)
for w in h1 h2 h2w; do
  a=$($S db -attach "$T/lake" -f line -c "from geo_weights | where wid == '$w' and i != j | count() | values f'{this}'")
  e=$($S -f line -c "where t == 'weights' and key == '$w' | values f'{pairs - 82}'" $V/expected-r.jsonl)
  if [ "$a" = "$e" ]; then report ok "weights_hex: $w, $a pairs, as R"; else report bad "weights_hex: $w, $a pairs, R $e"; fi
done

# ---------------------------------------------------------------- p_adjust
for s in small one edges ties nulls unif mixed; do
  for m in BH fdr holm; do
    $S $L -j -c "where set == '$s' | sort i | values {i, p} | spatial.p_adjust '$m' | values {key:f'$s $m {i}', p_adj}" $V/pvals.jsonl
  done
done > "$T/pa.jsonl"
$S -f line -c "
  from '$V/expected-r.jsonl' | where t == 'p_adjust'
  | join (from '$T/pa.jsonl') as {R, O} on R.key = O.key
  | values {same:(R.p_adj is null and O.p_adj is null) or R.p_adj == O.p_adj}
  | aggregate n:=count(), bad:=count() filter (not same)
  | values f'{n == 10590 and bad == 0 ? \"ok\" : \"bad\"} p_adjust: {n} values of p.adjust in R (BH, fdr, holm), {bad} different'" > "$T/r.txt"
report $(cat "$T/r.txt")

# ---------------------------------------------------------------- gi_star_perm
for w in h1 h2 h2w; do
  for f in n l; do
    x=$([ $f = n ] && echo "n * 1.0" || echo "log(1.0 + n)")
    $S db -attach "$T/lake" $L -j -c "from hex | values {id, v:$x} | spatial.gi_star_perm '$w', 199, 7
      | values {t:'gi_star_perm', key:f'$w $f {id}', g, e_g, var_g, z, p, p_sim, p_folded, skewness, kurtosis}"
    $S db -attach "$T/lake" $L -j -c "from hex | values {id, v:$x} | spatial.gi_star '$w' | values {t:'gi_star', key:f'$w $f {id}', g}"
    $S db -attach "$T/lake" $L -j -c "from hex | values {id, v:$x} | spatial.gi_star_perm '$w', 9999, 11
      | where e_g is not null | values {t:'gi_star_perm_r', key:f'$w $f {id}', p_folded, e_g}"
  done
done > "$T/gs.jsonl"
$S -f line -c "
  from '$V/expected-r.jsonl' | where t == 'gi_star_perm'
  | unnest e:=flatten(this) with t, key | values {key, field:e.path[0], r:e.value} | where field not in ['t', 'key']
  | join (from '$T/gs.jsonl' | where t == 'gi_star_perm' | unnest e:=flatten(this) with key | values {key, field:e.path[0], a:e.value}) as {R, O}
    on R.key = O.key and R.field = O.field
  | values {ok:(R.r is null and O.a is null) or (R.r is not null and O.a is not null and abs(O.a - R.r) <= 1e-9 * greatest(abs(O.a), abs(R.r)) + 1e-14),
            rel:R.r is not null and O.a is not null and greatest(abs(O.a), abs(R.r)) > 0.0 ? abs(O.a - R.r) / greatest(abs(O.a), abs(R.r)) : 0.0}
  | aggregate n:=count(), bad:=count() filter (not ok), rel:=max(rel)
  | values f'{n == 4428 and bad == 0 ? \"ok\" : \"bad\"} gi_star_perm (the same draws in R): {n} values, {bad} beyond 1e-9, largest relative gap {rel}'" > "$T/r.txt"
report $(cat "$T/r.txt")
$S -f line -c "
  from '$T/gs.jsonl' | where t == 'gi_star'
  | join (from '$T/gs.jsonl' | where t == 'gi_star_perm') as {A, B} on A.key = B.key
  | values abs(A.g - B.g) <= 1e-12 * abs(A.g)
  | aggregate n:=count(), bad:=count() filter (not this)
  | values f'{n == 492 and bad == 0 ? \"ok\" : \"bad\"} gi_star_perm: g = the g of gi_star, {n} units, {bad} beyond 1e-12'" > "$T/r.txt"
report $(cat "$T/r.txt")
$S -f line -c "
  from '$V/expected-r.jsonl' | where t == 'gi_star_perm_r' and not grep('h2w', key)
  | join (from '$T/gs.jsonl' | where t == 'gi_star_perm_r') as {R, O} on R.key = O.key
  | values {dp:abs(O.p_folded - R.p_folded) / (sqrt((O.p_folded + R.p_folded) / 2.0 * (1.0 - (O.p_folded + R.p_folded) / 2.0) * 2.0 / 9999.0) + 2.0 / 10000.0),
            de:abs(O.e_g - R.e_g) / sqrt(R.var_g * 2.0 / 9999.0)}
  | aggregate n:=count(), bad:=count() filter (dp > 4.0 or de > 4.5), dp:=max(dp), de:=max(de)
  | values f'{n == 324 and bad == 0 ? \"ok\" : \"bad\"} gi_star_perm (Monte Carlo, spdep::localG_perm): {n} units, {bad} beyond the error, largest gap {round(dp * 100) / 100} sd (p), {round(de * 100) / 100} sd (E)'" > "$T/r.txt"
report $(cat "$T/r.txt")

# ---------------------------------------------------------------- edge cases
X="from hex | values {id, v:n * 1.0}"
c() { printf '%s\n' "-- $1"; $S db -attach "$T/lake" $L -s -c "$2" 2>&1; }
{
c "hex_cell_xy: an integer size, the origin" "values spatial.hex_cell_xy(0, 0, 1)"
c "weights_hex: K 0, K 51, K 1.5 (one error each)" "values {id:1, c:0, r:0} | spatial.weights_hex 'e', 0"
c "" "values {id:1, c:0, r:0} | spatial.weights_hex 'e', 51"
c "" "values {id:1, c:0, r:0} | spatial.weights_hex 'e', 1.5"
c "weights_hex: c not an integer, a null id, a hexagon twice" "values {id:1, c:0.5, r:0}, {id:null, c:1, r:0}, {id:3, c:2, r:0}, {id:4, c:2, r:0}, {id:5, c:3, r:0} | spatial.weights_hex 'e', 1"
c "weights_hex: negative rows, odd and even" "values {id:'a', c:-1, r:-1}, {id:'b', c:-1, r:-2}, {id:'c', c:0, r:-2}, {id:'d', c:-2, r:-1} | spatial.weights_hex 'e', 1"
c "p_adjust: an unknown method (one error)" "values {p:0.1}, {p:0.2} | spatial.p_adjust 'bonferroni'"
c "p_adjust: p beyond 1, negative, a string, NaN, missing; the others adjusted among themselves" "values {id:1, p:1.5}, {id:2, p:-0.1}, {id:3, p:'0.1'}, {id:4, p:0.0/0.0}, {id:5}, {id:6, p:0.01}, {id:7, p:0.02}, {id:8, p:null} | spatial.p_adjust 'BH'"
c "p_adjust: no p at all" "values {id:1, p:null} | spatial.p_adjust 'holm'"
c "p_adjust: an integer p" "values {p:0}, {p:1} | spatial.p_adjust 'holm'"
c "gi_star_perm: NSIM 0, seed 0 (one error each)" "$X | spatial.gi_star_perm 'h1', 0, 1"
c "" "$X | spatial.gi_star_perm 'h1', 9, 0"
c "gi_star_perm: the island 82 (no simulation: nulls)" "$X | spatial.gi_star_perm 'h1', 99, 1 | where id == 82"
c "gi_star_perm: all the values equal" "from hex | values {id, v:2.0} | spatial.gi_star_perm 'h1', 9, 1"
c "gi_star_perm: values that sum to 0" "from hex | values {id, v:id % 2 == 0 ? 1.0 : -1.0} | spatial.gi_star_perm 'h1', 9, 1"
c "gi_star_perm: two units" "values {id:1, v:1.0}, {id:2, v:2.0} | spatial.gi_star_perm 'h1', 9, 1"
c "gi_star_perm: a null value (an error), the 82 others tested" "$X | fork (pass) (head 1 | values {id:99, v:null}) | spatial.gi_star_perm 'h1', 9, 1 | values is_error(this) ? this : {id} | aggregate n:=count() by e:=is_error(this) | sort e"
} > "$T/edge.sup"
if cmp -s "$T/edge.sup" $V/expected-edge.sup; then report ok "edge cases: as expected-edge.sup"
else report bad "edge cases: differ from expected-edge.sup"; diff "$T/edge.sup" $V/expected-edge.sup || true; fi
a=$($S db -attach "$T/lake" $L -s -c "$X | spatial.gi_star_perm 'h2', 499, 5" | cksum)
b=$($S db -attach "$T/lake" $L -s -c "$X | spatial.gi_star_perm 'h2', 499, 5" | cksum)
if [ "$a" = "$b" ]; then report ok "gi_star_perm: the same output twice for the same seed"; else report bad "gi_star_perm: two runs differ"; fi
exit $failed
