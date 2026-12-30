# spatial.p_adjust {#spatialp_adjust}

*Opérateur*

Ajuste des valeurs p pour des tests multiples : Benjamini-Hochberg et Holm

## Synopsis {#synopsis}

```
spatial.p_adjust <method>
```
```
entrée:  {p: number | null, ...}
sortie:  les mêmes lignes, dans leur ordre, avec p_adj: float64
```

Bibliothèque : `geo-perm.spq` (avec `geo-types.spq`, `geo.spq`, `geo-rel.spq`, `geo-knn.spq`, `st.spq`, `st-extra.spq`,
`geo-stats.spq` et `geo-points.spq`). Équivalent R : `stats::p.adjust(p, method)` avec les méthodes `"BH"` (ou
`"fdr"`) et `"holm"`. PostGIS n'offre aucun équivalent.

## En un coup d'œil {#at-a-glance}

| | |
|---|---|
| Unités | `p_adj` : une valeur p, de 0 à 1 |
| Cas limites | un `p` nul donne un `p_adj` nul et ne compte pas parmi les tests (le `NA` de R) ; un `p` qui n'est pas un nombre de 0 à 1, ou une ligne sans `p` : écarté et renvoyé comme une erreur |
| Limites | `<method>` : `"BH"`, `"fdr"` (la même) ou `"holm"` ; au plus 1 048 576 valeurs p ; un appel ajuste ensemble toutes ses lignes d'entrée |
| Lire le résultat | avec `"BH"`, parmi les unités retenues à `p_adj` ≤ 0,05, au plus 5 % environ sont de fausses découvertes ; avec `"holm"`, la probabilité d'un seul faux positif parmi elles est d'au plus 5 % |
| Voir aussi | [spatial.gi_star_perm](geo_gi_star_perm.md), [spatial.gi_star](geo_gi.md), [spatial.lisa_perm](geo_moran_mc.md), [Points chauds et taux](../statistiques/hotspots.md) |

## Description {#description}

Une carte de points chauds teste chaque unité : avec 10 000 hexagones et un seuil de 5 %, le hasard à lui seul en rend
environ 500 « significatifs ». `spatial.p_adjust` relève les valeurs p pour que le seuil vaille pour la carte entière
plutôt que pour chaque unité. Il lit le champ `p` de chaque ligne et ajoute `p_adj`, comme `p.adjust` de R, où `n` est
le nombre de valeurs p non nulles et `p_(1) ≤ … ≤ p_(n)`, les valeurs p en ordre croissant :

```
"BH"    p_adj_(i) = min(1, min sur j ≥ i de n / j × p_(j))         (Benjamini et Hochberg 1995)
"holm"  p_adj_(i) = min(1, max sur j ≤ i de (n - j + 1) × p_(j))   (Holm 1979)
```

**`"BH"`** (ou `"fdr"`) contrôle le taux de fausses découvertes : parmi les unités retenues à `p_adj` ≤ 0,05, on
s'attend à au plus 5 % environ de fausses découvertes. C'est le choix habituel pour une carte, car il conserve la
plupart des vrais points. **`"holm"`** contrôle le taux d'erreur de la famille : la probabilité d'un seul faux positif
est d'au plus 5 %. Plus strict, il ne garde que les points les plus forts.

Les lignes gardent leur ordre et leurs autres champs : la sortie d'une statistique peut donc entrer telle quelle.
`spatial.gi_star` et `spatial.lisa` ont un champ `p` ; pour les tests par permutation, choisissez d'abord la valeur p
(`values {...this, p:p_sim}`). Toutes les lignes d'entrée sont ajustées ensemble : pour ajuster des groupes à part
(une carte par année), lancez une requête par groupe. Les valeurs sont celles de R, au dernier bit près.

## Exemples {#examples}

---

Dix valeurs p, ajustées par Benjamini-Hochberg :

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

Cinq tests sont sous 5 % pris isolément ; deux le restent une fois ajustés.

---

Les mêmes par la méthode de Holm, plus stricte, les trois premiers :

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

Une valeur p nulle n'est pas un test ; une valeur p hors de l'intervalle produit une erreur :

```mdtest-command dir=lib
super -s -c "import spatial values {id:1, p:0.02}, {id:2, p:null}, {id:3, p:1.2}, {id:4, p:0.01} | spatial.p_adjust 'BH'"
```
```mdtest-output
{id:1,p:0.02,p_adj:0.02}
{id:2,p:null,p_adj:null}
error({message:"spatial.p_adjust: p must be a number from 0 to 1",on:{id:3,p:1.2}})
{id:4,p:0.01,p_adj:0.02}
```

## Usages courants {#common-uses}

**Points chauds sur une carte de nombreuses unités.** Ajustez les valeurs p du G*i avant de tracer les classes, comme
dans la chaîne de [spatial.gi_star_perm](geo_gi_star_perm.md#common-uses) : `spatial.gi_star_perm` (ou
`spatial.gi_star`), puis `spatial.p_adjust 'BH'`, puis les classes tirées de `p_adj`. Indiquez la méthode avec la
carte : « significatif au seuil de 5 %, taux de fausses découvertes contrôlé par Benjamini-Hochberg ».

**Moran local.** Même démarche après [spatial.lisa](geo_moran.md) ou [spatial.lisa_perm](geo_moran_mc.md) (`values
{...this, p:p_sim}`), avant de retenir les grappes HH et LL.
