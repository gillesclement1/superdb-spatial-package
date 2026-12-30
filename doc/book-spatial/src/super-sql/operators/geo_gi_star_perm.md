# spatial.gi_star_perm

*Operator*

Getis and Ord's G*i with p-values from conditional permutations instead of the normal approximation

## Synopsis

```
spatial.gi_star_perm <wid>, <nsim>, <seed>
```
```
input:   {id: any, v: number}
output:  {id, v, g, e_g, var_g, z, p, p_sim, p_folded, skewness, kurtosis}     (one row per id)
```

Library: `geo-perm.spq` (with `geo-types.spq`, `geo.spq`, `geo-rel.spq`, `geo-knn.spq`, `st.spq`, `st-extra.spq`,
`geo-stats.spq` and `geo-points.spq`); the weights `<wid>` are in the table `geo_weights` ([spatial.weights_*](geo_weights.md)).
Equivalent in R: `spdep::localG_perm(x, listw, nsim, zero.policy = TRUE)` on weights that include each unit
(`include.self`), its `internals` attribute.  No equivalent in PostGIS.

## At a Glance

| | |
|---|---|
| Units | `g`, `e_g`: a share of the total of the values, no unit; `z`: a z-score; `p`, `p_sim`, `p_folded`: p-values |
| Edge cases | a unit without a neighbour other than itself has no simulation: `g` only, its other columns null; values all equal, or that sum to 0: an error; a null or NaN value: left out, given back as an error |
| Limitations | `nsim` from 1 to 9,999, `seed` an integer from 1; at least 3 units; more than 500,000,000 draws (units × `nsim` × the largest number of neighbours) are refused; the p-values differ from R's by the Monte Carlo error, about `sqrt(p (1 - p) / nsim)` |
| How to read the result | `g` above `e_g` (a positive `z`) is a hot spot, below a cold spot; `p_sim` is two-sided; a `p_sim` of 0 reads p < 1 / (nsim + 1).  Over many units, adjust the p-values with [spatial.p_adjust](geo_p_adjust.md) |
| Related | [spatial.gi, spatial.gi_star](geo_gi.md), [spatial.weights_hex](geo_weights.md), [spatial.p_adjust](geo_p_adjust.md), [spatial.moran_mc, spatial.lisa_perm](geo_moran_mc.md), [Hot Spots and Rates](../statistiques/hotspots.md) |

## Description

[spatial.gi_star](geo_gi.md) gives a z-score and its p-value from the normal distribution.  For counts that are rare
and skewed (many zeros, a few large values), that p-value is too optimistic: the sum of a few neighbours is far
from normal.  `spatial.gi_star_perm` asks chance instead: for each unit, its own value stays, the values of its
other neighbours are drawn from the other units, `nsim` times (with replacement, `localG_perm`'s default), and G*i
is computed each time.

`g` is the observed G*i, as in `spatial.gi_star`: the weighted sum of the values of the unit and of its neighbours,
divided by the sum of all the values; the unit counts with the weight of its pair `(i, i)` when the matrix has one,
1 otherwise.  `e_g` and `var_g` are the mean and variance of the simulated values, `z = (g - e_g) / sqrt(var_g)`
and `p` its two-sided normal p-value; `p_sim` is the two-sided p-value from the rank of `g` among the simulated
values (spdep's `Pr(z != E(Gi)) Sim`), `p_folded` the folded one (`Pr(folded) Sim`: the smaller tail, plus one,
over `nsim + 1`), `skewness` and `kurtosis` those of the simulated values (e1071's type 3, as spdep).  `e_g`,
`var_g` and `z` are those of the permutations, not the analytic ones of `spatial.gi_star`: the two z differ.

**Reproducible.**  The draws come from the generator of [spatial.generatepoints](../functions/st_points.md)
(L'Ecuyer 1988, a stream of its own for each seed), as for [spatial.lisa_perm](geo_moran_mc.md): the same seed gives
the same p-values, on any computer; record the seed with the result.  Simulation `p` of the unit of rank `k` (in the
order of `id`, from 0) draws its other neighbours from draw `(k nsim + p) Cmax`, `Cmax` the largest number of
neighbours.  R uses another generator, so its p-values differ from these by the Monte Carlo error.  A simulated
value equal to the observed one up to rounding (a relative 1e-12) is a tie: with counts, many simulated sums are
exactly the observed one, and R, which compares exactly, can rank such a tie on either side when the weights are not
whole numbers.

**Limits.**  `nsim` is an integer from 1 to 9,999, `seed` an integer from 1.  The values should be positive counts
or amounts, as for `spatial.gi_star`: G*i is a share of their sum, and values that sum to 0 are an error.  A unit
whose only neighbour is itself (an island) has no simulation.  The work grows as units × `nsim` × the largest
number of neighbours: 12 s and 160 MB for 9,400 hexagons of 1 km² with their two rings of neighbours (18) and 999
permutations.  More than 500,000,000 draws are refused, with one error.

## Examples

---

The 30 hexagons of 1 km² of [spatial.gi_star](geo_gi.md), around the strongest hot spot of contaminated sites in
Montréal (`n` the number of sites), with their neighbours up to the second ring, from [spatial.weights_hex](geo_weights.md):

```mdtest-input hexmtl.json
{"id":1,"c":-373,"r":191,"n":7}
{"id":2,"c":-373,"r":192,"n":6}
{"id":3,"c":-373,"r":193,"n":4}
{"id":4,"c":-373,"r":194,"n":1}
{"id":5,"c":-373,"r":195,"n":8}
{"id":6,"c":-372,"r":191,"n":5}
{"id":7,"c":-372,"r":192,"n":2}
{"id":8,"c":-372,"r":193,"n":1}
{"id":9,"c":-372,"r":194,"n":2}
{"id":10,"c":-372,"r":195,"n":0}
{"id":11,"c":-371,"r":191,"n":21}
{"id":12,"c":-371,"r":192,"n":8}
{"id":13,"c":-371,"r":193,"n":7}
{"id":14,"c":-371,"r":194,"n":0}
{"id":15,"c":-371,"r":195,"n":1}
{"id":16,"c":-370,"r":191,"n":5}
{"id":17,"c":-370,"r":192,"n":21}
{"id":18,"c":-370,"r":193,"n":12}
{"id":19,"c":-370,"r":194,"n":7}
{"id":20,"c":-370,"r":195,"n":11}
{"id":21,"c":-369,"r":191,"n":10}
{"id":22,"c":-369,"r":192,"n":24}
{"id":23,"c":-369,"r":193,"n":26}
{"id":24,"c":-369,"r":194,"n":23}
{"id":25,"c":-369,"r":195,"n":11}
{"id":26,"c":-368,"r":192,"n":12}
{"id":27,"c":-368,"r":193,"n":5}
{"id":28,"c":-368,"r":194,"n":34}
{"id":29,"c":-367,"r":192,"n":3}
{"id":30,"c":-367,"r":194,"n":0}
```

```mdtest-command dir=lib
super db init -q ~/lake
for t in "wid geo_weights" "c hexmtl"; do super db -attach ~/lake create -q -orderby $t; done
super db -attach ~/lake load -q -use hexmtl ~/hexmtl.json
super db -attach ~/lake -o /dev/null -c "import spatial from hexmtl | values {id, c, r} | spatial.weights_hex 'h2', 2 | load geo_weights"
super db -attach ~/lake -s -c "from geo_weights | aggregate n:=count() by i | aggregate pairs:=sum(n), most:=max(n)"
```
```mdtest-output
{pairs:348,most:18}
```

---

G*i against 9,999 conditional permutations, next to the analytic z and p of `spatial.gi_star`, for the six hexagons
with the smallest analytic p-value:

```mdtest-command dir=lib
super db -attach ~/lake -s -c "import spatial
  from hexmtl | values {id, v:n} | spatial.gi_star 'h2' | values {id, za:z, pa:p}
  | join (from hexmtl | values {id, v:n} | spatial.gi_star_perm 'h2', 9999, 1) as {A, P} on A.id = P.id
  | sort A.pa | head 6
  | values {id:A.id, z_analytic:round(A.za * 100) / 100, p_analytic:round(A.pa * 1e4) / 1e4,
            z:round(P.z * 100) / 100, p_sim:round(P.p_sim * 1e4) / 1e4}"
```
```mdtest-output
{id:22,z_analytic:3.25,p_analytic:0.0012,z:2.24,p_sim:0.0432}
{id:9,z_analytic:-3.01,p_analytic:0.0026,z:-2.27,p_sim:0.0074}
{id:3,z_analytic:-2.85,p_analytic:0.0044,z:-2.15,p_sim:0.0138}
{id:18,z_analytic:2.7,p_analytic:0.007,z:1.64,p_sim:0.1112}
{id:26,z_analytic:2.68,p_analytic:0.0074,z:2.07,p_sim:0.0552}
{id:4,z_analytic:-2.64,p_analytic:0.0084,z:-2.18,p_sim:0.007}
```

On these skewed counts the analytic p-values are smaller than those of the permutations: two to three times for
the cold spots, fifteen to thirty-five times for the hot ones.  Hexagon 18 is significant at 1 % for the normal
distribution, not even at 10 % for chance.

---

The parameters are checked, once:

```mdtest-command dir=lib
super db -attach ~/lake -s -c "import spatial from hexmtl | values {id, v:n} | spatial.gi_star_perm 'h2', 999, 0"
```
```mdtest-output
error({message:"spatial.gi_star_perm: the seed must be an integer >= 1",on:0})
```

## Common uses

*Speed at scale: [Spatial statistics](../../benchmarks.md#statistics) in Benchmarks.*

**Hot spots of rare events on hexagons, in classes of confidence.**  The usual chain: count the events in hexagons
of the grid ([spatial.hex_cell](geo_hex.md)), with 0 where none falls (the hexagons of the study area come from
[spatial.scan](geo_scan.md)); weights by rings ([spatial.weights_hex](geo_weights.md)); G*i by permutations; the
p-values adjusted for the number of hexagons tested ([spatial.p_adjust](geo_p_adjust.md), Benjamini-Hochberg); then
a class 99, 95 or 90 %, with the sign of the spot:

```mdtest-command dir=lib
super db -attach ~/lake -s -c "import spatial
  from hexmtl | values {id, v:n} | spatial.gi_star_perm 'h2', 9999, 1
  | values {id, z, p:p_sim} | spatial.p_adjust 'BH'
  | values {id, class:(z > 0 ? 1 : -1) * (p_adj <= 0.01 ? 99 : p_adj <= 0.05 ? 95 : p_adj <= 0.10 ? 90 : 0)}
  | aggregate ids:=collect(id) by class | values {class, ids:[unnest ids | sort this]} | sort class"
```
```mdtest-output
{class:-95,ids:[5]}
{class:-90,ids:[4,9]}
{class:0,ids:[1,2,3,6,7,8,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30]}
```

Once corrected for the 30 tests, three hexagons of the western edge remain, as cold spots: 5 at 95 %, 4 and 9 at
90 %.  On 30 hexagons, G*i compares each one with these 30 only, and the hot centre of the map is the norm here.
