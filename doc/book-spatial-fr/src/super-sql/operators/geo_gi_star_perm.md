# spatial.gi_star_perm {#spatialgi_star_perm}

*Opérateur*

Calcule le G*i de Getis et Ord avec des valeurs p obtenues par permutation conditionnelle plutôt que par
l'approximation normale

## Synopsis {#synopsis}

```
spatial.gi_star_perm <wid>, <nsim>, <seed>
```
```
entrée:  {id: any, v: number}
sortie:  {id, v, g, e_g, var_g, z, p, p_sim, p_folded, skewness, kurtosis}     (une ligne par id)
```

Bibliothèque : `geo-perm.spq` (avec `geo-types.spq`, `geo.spq`, `geo-rel.spq`, `geo-knn.spq`, `st.spq`, `st-extra.spq`,
`geo-stats.spq` et `geo-points.spq`) ; les pondérations `<wid>` se trouvent dans la table `geo_weights`
([spatial.weights_*](geo_weights.md)). Équivalent R : `spdep::localG_perm(x, listw, nsim, zero.policy = TRUE)` sur des
pondérations qui incluent chaque unité (`include.self`), son attribut `internals`. PostGIS n'offre aucun équivalent.

## En un coup d'œil {#at-a-glance}

| | |
|---|---|
| Unités | `g`, `e_g` : une part du total des valeurs, sans unité ; `z` : cote z ; `p`, `p_sim`, `p_folded` : valeurs p |
| Cas limites | une unité sans autre voisine qu'elle-même ne fait l'objet d'aucune simulation : seul `g` est rempli, les autres colonnes sont null ; valeurs toutes égales, ou de somme nulle : une erreur ; valeur nulle ou NaN : écartée et renvoyée comme une erreur |
| Limites | `nsim` : de 1 à 9 999 ; `seed` : un entier supérieur ou égal à 1 ; au moins 3 unités ; plus de 500 000 000 de tirages (unités × `nsim` × plus grand nombre de voisins) sont refusés ; les valeurs p s'écartent de celles de R de l'erreur de Monte-Carlo, environ `sqrt(p (1 - p) / nsim)` |
| Lire le résultat | `g` supérieur à `e_g` (un `z` positif) signale un point chaud, inférieur, un point froid ; `p_sim` est bilatérale ; une `p_sim` de 0 se lit p < 1 / (nsim + 1). Sur de nombreuses unités, ajustez les valeurs p avec [spatial.p_adjust](geo_p_adjust.md) |
| Voir aussi | [spatial.gi, spatial.gi_star](geo_gi.md), [spatial.weights_hex](geo_weights.md), [spatial.p_adjust](geo_p_adjust.md), [spatial.moran_mc, spatial.lisa_perm](geo_moran_mc.md), [Points chauds et taux](../statistiques/hotspots.md) |

## Description {#description}

[spatial.gi_star](geo_gi.md) donne une cote z et sa valeur p selon la loi normale. Pour des comptes rares et
asymétriques (beaucoup de zéros, quelques grandes valeurs), cette valeur p est trop optimiste : la somme de quelques
voisins est loin de suivre une loi normale. `spatial.gi_star_perm` interroge plutôt le hasard. Pour chaque unité, sa
propre valeur reste en place, et les valeurs de ses autres voisins sont tirées parmi les autres unités, `nsim` fois
(avec remise, comportement par défaut de `localG_perm`) ; le G*i est recalculé chaque fois.

`g` est le G*i observé, comme dans `spatial.gi_star` : la somme pondérée des valeurs de l'unité et de ses voisins,
divisée par la somme de toutes les valeurs. L'unité compte avec le poids de sa paire `(i, i)` lorsque la matrice en a
une, et 1 sinon. `e_g` et `var_g` donnent la moyenne et la variance des valeurs simulées ; `z = (g - e_g) /
sqrt(var_g)`, et `p` est la valeur p bilatérale correspondante sous l'approximation normale. `p_sim` est la valeur p
bilatérale déduite du rang de `g` parmi les valeurs simulées (le `Pr(z != E(Gi)) Sim` de spdep), et `p_folded`, la
valeur repliée (`Pr(folded) Sim` : l'effectif de la plus petite queue, plus un, divisé par `nsim + 1`). `skewness` et
`kurtosis` décrivent l'asymétrie et l'aplatissement des valeurs simulées (le type 3 d'e1071, comme dans spdep).
`e_g`, `var_g` et `z` sont ceux des permutations, et non les valeurs analytiques de `spatial.gi_star` : les deux z
diffèrent.

**Reproductibilité.** Les tirages proviennent du générateur de [spatial.generatepoints](../functions/st_points.md)
(L'Ecuyer 1988, un flux propre à chaque graine), comme pour [spatial.lisa_perm](geo_moran_mc.md) : la même graine
donne les mêmes valeurs p, sur tout ordinateur ; consignez-la avec le résultat. La simulation `p` de l'unité de rang
`k` (dans l'ordre des `id`, à partir de 0) tire ses autres voisins à partir du tirage `(k nsim + p) Cmax`, où `Cmax`
est le plus grand nombre de voisins. R emploie un autre générateur : ses valeurs p s'écartent donc de celles-ci de
l'erreur de Monte-Carlo. Une valeur simulée égale à la valeur observée, à l'arrondi près (1e-12 en valeur relative),
compte comme ex aequo. Avec des comptes, beaucoup de sommes simulées valent exactement la somme observée, et R, qui
compare les valeurs exactement, peut classer un tel ex aequo d'un côté ou de l'autre lorsque les poids ne sont pas
des nombres entiers.

**Limites.** `nsim` doit être un entier de 1 à 9 999, et `seed` un entier supérieur ou égal à 1. Les valeurs devraient
être des comptes ou des montants positifs, comme pour `spatial.gi_star` : le G*i est une part de leur somme, et des
valeurs de somme nulle produisent une erreur. Une unité dont la seule voisine est elle-même (une île) ne fait l'objet
d'aucune simulation. Le travail croît comme unités × `nsim` × plus grand nombre de voisins : 12 s et 160 Mo pour
9 400 hexagones de 1 km², avec leurs deux anneaux de voisins (18) et 999 permutations. Au-delà de 500 000 000 de
tirages, l'opérateur refuse le calcul et renvoie une seule erreur.

## Exemples {#examples}

---

Les 30 hexagones de 1 km² de [spatial.gi_star](geo_gi.md), autour du point chaud le plus fort des terrains contaminés de
Montréal (`n` est le nombre de terrains), avec leurs voisins jusqu'au deuxième anneau, tirés de
[spatial.weights_hex](geo_weights.md) :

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

Le G*i comparé à 9 999 permutations conditionnelles, à côté de la cote z et de la valeur p analytiques de
`spatial.gi_star`, pour les six hexagones dont la valeur p analytique est la plus petite :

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

Sur ces comptes asymétriques, les valeurs p analytiques sont plus petites que celles des permutations : deux à trois
fois pour les points froids, quinze à trente-cinq fois pour les points chauds. L'hexagone 18 est significatif au
seuil de 1 % selon la loi normale, mais pas même au seuil de 10 % selon le hasard.

---

Les paramètres sont vérifiés, une seule fois :

```mdtest-command dir=lib
super db -attach ~/lake -s -c "import spatial from hexmtl | values {id, v:n} | spatial.gi_star_perm 'h2', 999, 0"
```
```mdtest-output
error({message:"spatial.gi_star_perm: the seed must be an integer >= 1",on:0})
```

## Usages courants {#common-uses}

*Performances à grande échelle : [Statistique spatiale](../../benchmarks.md#statistics) dans les Bancs d'essai.*

**Points chauds d'événements rares sur des hexagones, en classes de confiance.** La chaîne habituelle : compter les
événements dans les hexagones de la grille ([spatial.hex_cell](geo_hex.md)), avec 0 là où il n'en tombe aucun (les
hexagones de la zone d'étude viennent de [spatial.scan](geo_scan.md)) ; des pondérations par anneaux
([spatial.weights_hex](geo_weights.md)) ; le G*i par permutation ; les valeurs p ajustées au nombre d'hexagones testés
([spatial.p_adjust](geo_p_adjust.md), Benjamini-Hochberg) ; puis une classe de 99, 95 ou 90 %, avec le signe du point :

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

Une fois corrigés pour les 30 tests, il reste trois hexagones de la bordure ouest, tous des points froids : 5 au
seuil de 95 %, 4 et 9 au seuil de 90 %. Sur 30 hexagones, le G*i compare chacun à ces 30 seulement, et le centre chaud
de la carte devient ici la norme.
