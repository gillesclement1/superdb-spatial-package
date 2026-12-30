# spatial.p_adjust

*Operator*

p-values adjusted for multiple tests: Benjamini-Hochberg and Holm

## Synopsis

```
spatial.p_adjust <method>
```
```
input:   {p: number | null, ...}
output:  the same rows, in their order, with p_adj: float64
```

Library: `geo-perm.spq` (with `geo-types.spq`, `geo.spq`, `geo-rel.spq`, `geo-knn.spq`, `st.spq`, `st-extra.spq`,
`geo-stats.spq` and `geo-points.spq`).  Equivalent in R: `stats::p.adjust(p, method)` with the methods `"BH"`
(or `"fdr"`) and `"holm"`.  No equivalent in PostGIS.

## At a Glance

| | |
|---|---|
| Units | `p_adj`: a p-value, from 0 to 1 |
| Edge cases | a null `p` gives a null `p_adj` and does not count among the tests (R's `NA`); a `p` that is not a number from 0 to 1, or a row without `p`: left out, given back as an error |
| Limitations | `<method>` `"BH"`, `"fdr"` (the same) or `"holm"`; at most 1,048,576 p-values; one call adjusts all its input rows together |
| How to read the result | with `"BH"`, the units with `p_adj` ≤ 0.05 are a set where about 5 % at most are false discoveries; with `"holm"`, the chance of even one false positive among them is 5 % at most |
| Related | [spatial.gi_star_perm](geo_gi_star_perm.md), [spatial.gi_star](geo_gi.md), [spatial.lisa_perm](geo_moran_mc.md), [Hot Spots and Rates](../statistiques/hotspots.md) |

## Description

A map of hot spots tests every unit: with 10,000 hexagons and a threshold of 5 %, chance alone makes about 500 of
them "significant".  `spatial.p_adjust` raises the p-values so that the threshold holds for the whole map rather
than for each unit.  It reads the field `p` of every row and adds `p_adj`, as R's `p.adjust`, `n` the number of
non-null p-values and `p_(1) ≤ … ≤ p_(n)` the p-values in increasing order:

```
"BH"    p_adj_(i) = min(1, min over j ≥ i of n / j × p_(j))         (Benjamini and Hochberg 1995)
"holm"  p_adj_(i) = min(1, max over j ≤ i of (n - j + 1) × p_(j))   (Holm 1979)
```

**`"BH"`** (or `"fdr"`) controls the false discovery rate: among the units kept at `p_adj` ≤ 0.05, about 5 % at
most are expected to be false discoveries.  It is the usual choice for a map: it keeps most of the real spots.
**`"holm"`** controls the family-wise error rate: the chance of even one false positive is at most 5 %; it is
stricter, and keeps only the strongest spots.

The rows keep their order and their other fields, so a statistic's output goes in as it is: `spatial.gi_star` and
`spatial.lisa` have a field `p`; for the permutation tests, choose the p-value first (`values {...this,
p:p_sim}`).  All the input rows are adjusted together: to adjust groups apart (a map per year), run one query per
group.  The values are those of R, to the last bit.

## Examples

---

Ten p-values, adjusted by Benjamini-Hochberg:

```mdtest-command dir=lib
super -s -c "import spatial
  values {test:'a', p:0.001}, {test:'b', p:0.008}, {test:'c', p:0.039}, {test:'d', p:0.041}, {test:'e', p:0.042},
         {test:'f', p:0.06}, {test:'g', p:0.074}, {test:'h', p:0.205}, {test:'i', p:0.212}, {test:'j', p:0.216}
  | spatial.p_adjust 'BH' | values {test, p, bh:round(p_adj * 1e4) / 1e4}"
```
```mdtest-output
{test:"a",p:0.001,bh:0.01}
{test:"b",p:0.008,bh:0.04}
{test:"c",p:0.039,bh:0.084}
{test:"d",p:0.041,bh:0.084}
{test:"e",p:0.042,bh:0.084}
{test:"f",p:0.06,bh:0.1}
{test:"g",p:0.074,bh:0.1057}
{test:"h",p:0.205,bh:0.216}
{test:"i",p:0.212,bh:0.216}
{test:"j",p:0.216,bh:0.216}
```

Five tests are below 5 % alone; two remain once adjusted.

---

The same by Holm, stricter, the first three:

```mdtest-command dir=lib
super -s -c "import spatial
  values {test:'a', p:0.001}, {test:'b', p:0.008}, {test:'c', p:0.039}, {test:'d', p:0.041}, {test:'e', p:0.042},
         {test:'f', p:0.06}, {test:'g', p:0.074}, {test:'h', p:0.205}, {test:'i', p:0.212}, {test:'j', p:0.216}
  | spatial.p_adjust 'holm' | values {test, holm:round(p_adj * 1e4) / 1e4} | head 3"
```
```mdtest-output
{test:"a",holm:0.01}
{test:"b",holm:0.072}
{test:"c",holm:0.312}
```

---

A null p-value is not a test; a p-value out of range is an error:

```mdtest-command dir=lib
super -s -c "import spatial values {id:1, p:0.02}, {id:2, p:null}, {id:3, p:1.2}, {id:4, p:0.01} | spatial.p_adjust 'BH'"
```
```mdtest-output
{id:1,p:0.02,p_adj:0.02}
{id:2,p:null,p_adj:null}
error({message:"spatial.p_adjust: p must be a number from 0 to 1",on:{id:3,p:1.2}})
{id:4,p:0.01,p_adj:0.02}
```

## Common uses

**Hot spots on a map of many units.**  Adjust the p-values of G*i before drawing classes, as in the chain of
[spatial.gi_star_perm](geo_gi_star_perm.md#common-uses): `spatial.gi_star_perm` (or `spatial.gi_star`), then
`spatial.p_adjust 'BH'`, then the classes from `p_adj`.  Report the method with the map: "significant at 5 %, false
discovery rate controlled by Benjamini-Hochberg".

**Local Moran.**  The same after [spatial.lisa](geo_moran.md) or [spatial.lisa_perm](geo_moran_mc.md) (`values
{...this, p:p_sim}`), before keeping the clusters HH and LL.
