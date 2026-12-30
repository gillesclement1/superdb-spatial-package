# Points chauds et taux {#hot-spots-and-rates}

Où les valeurs se concentrent, comment cette concentration évolue dans le temps, et quels taux ne paraissent extrêmes
qu'en raison de la faiblesse des effectifs.

**Deux questions distinctes.** Un *point chaud* est une zone dont le voisinage, pris dans son ensemble, présente des
valeurs élevées : non pas une valeur élevée isolée, mais une grappe de valeurs élevées (le Gi\* de Getis-Ord, qui
s'appuie sur les [Pondérations spatiales](weights.md)). Un *taux* (des cas pour 1 000 personnes), lui, devient instable
là où la population est petite. Un village de 200 habitants qui compte un cas affiche le même taux qu'une ville de
200 000 habitants qui en compte 1 000, et les taux les plus extrêmes d'une carte appartiennent souvent aux plus petits
lieux. Le lissage bayésien empirique ([spatial.eb_rate](../operators/geo_eb_rate.md)) rapproche chaque taux d'une moyenne,
d'autant plus fortement que la population est petite. Aucune de ces deux méthodes n'explique pourquoi les valeurs sont
élevées.

| Entrée | Genre | Questions traitées | R |
|---|---|---|---|
| [spatial.gi, spatial.gi_star](../operators/geo_gi.md) | opérateurs | points chauds et points froids | `spdep::localG` |
| [spatial.gi_star_perm](../operators/geo_gi_star_perm.md) | opérateur | la même chose, avec des valeurs p tirées de permutations, pour des comptes rares ou asymétriques | `spdep::localG_perm` |
| [spatial.p_adjust](../operators/geo_p_adjust.md) | opérateur | quels points restent une fois pris en compte le nombre d'unités testées | `p.adjust` |
| [spatial.emerging_hotspots](../operators/geo_emerging_hotspots.md) | opérateur | points chauds et points froids dans le temps, et leur tendance | `sfdep::emerging_hotspot_analysis` |
| [spatial.eb_rate](../operators/geo_eb_rate.md) | opérateur | le lissage des taux des petites populations | `spdep::EBest`, `EBlocal` |
