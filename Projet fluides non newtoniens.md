# Écoulement fluide non newtonien — équations et méthodes

Ce document suit l’ordre des expériences donné dans le [README](README.md).
Il explique les équations et les termes assemblés par les fichiers `.edp`,
en regroupant les dérivations communes plutôt qu’en répétant le même calcul
pour chaque variante.

## 1. Modèle commun et discrétisation

### Géométrie et conditions aux limites

Tous les scripts construisent le même domaine plan : le disque unité, dont la
frontière extérieure est partagée entre les arcs supérieurs `C1` et inférieur
`C2`, moins le disque intérieur `D`, centré en `(0.3, 0)` et de rayon `0.5`.
Le maillage est triangulaire et les inconnues sont approchées par des éléments
finis `P1`.

Pour la vitesse scalaire `w`, les trois frontières sont de Dirichlet :
`w = 0` sur `C1`, `C2` et `D`. La température vérifie `T = 0` sur `C1`,
`T = 100` sur `D`, et une condition de flux normal prescrite sur `C2`
(nulle dans les scripts). Il n’y a donc pas de bord de Neumann pour l’équation
de `w` dans ces fichiers.

### Équations

Le problème de vitesse est
$$
-\nabla\cdot(\mu\nabla w)=\beta \quad\text{dans }\Omega,
\qquad
w=0\quad\text{sur }C_1\cup C_2\cup D.
$$
La loi de viscosité codée est
$$
\mu(T,\nabla w)
=\mu_0\exp[-\alpha(T-T_0)]\,q_\epsilon^{\,n-1},
\qquad
q_\epsilon=\sqrt{|\nabla w|^2+\epsilon^2}.
$$
La régularisation par `epsilon` évite une puissance singulière lorsque le
gradient s’annule. Lorsque `alpha = 0`, la viscosité ne dépend plus de `T`.
Lorsque `n = 1`, elle ne dépend plus de `grad(w)` non plus.

L’équation thermique est
$$
-\kappa\Delta T=\mu|\nabla w|^2 \quad\text{dans }\Omega,
$$
où `k` dans les fichiers `.edp` désigne la conductivité thermique `κ`
(habituellement fixée à `1`), et non l’indice d’itération.

### Formulations faibles

Soit `v` une fonction test nulle sur les bords de Dirichlet de l’équation
considérée. Après intégration par parties, la formulation faible de `w` est
$$
\int_\Omega \mu\nabla w\cdot\nabla v\,d\Omega
=\beta\int_\Omega v\,d\Omega.
$$
Pour une viscosité gelée, cette équation est linéaire en `w`.

En posant `Q = μ|∇w|²/κ` et `g = ∂T/∂n` sur `C2`, l’équation thermique
s’écrit
$$
\int_\Omega\nabla T\cdot\nabla v\,d\Omega
-\int_\Omega Qv\,d\Omega
-\int_{C_2}gv\,ds=0.
$$
Le signe du terme de bord correspond à la convention `g = ∂T/∂n`.
Les scripts prennent `g = 0`, de sorte que le terme disparaît. Ils assemblent
la source comme `μ|∇w|²/κ`.

## 2. Fil conducteur de l’exploitation des résultats

`Exploitation_resultats.ipynb` lit les sorties produites par les scripts et
compare les erreurs normalisées sur `w` et `μ`. Ses champs Markdown donnent
l’ordre des expériences développé ci-dessous : comparaison à `n = 0.9`,
diminution de `n`, problème couplé, continuation en alpha, puis méthode point
fixe suivie de Newton.

Le notebook rapporte que Newton converge plus vite dans le cas `n = 0.9`,
que les méthodes ralentissent lorsque `n` diminue, et que le point fixe est
plus robuste mais lent sur les essais couplés. Il indique aussi que la
continuation en alpha n’améliore pas toujours Newton et rappelle l’absence
d’un cas de référence pour valider tous les résultats. Ces constats décrivent
les calculs présentés, pas une propriété universelle des méthodes.

## 3. Comparaison Newton / point fixe pour `n = 0.9`

Les scripts concernés sont `Newton_vs_point_fixe_n=0.9/Point_fixe.edp`
et `Newton_vs_point_fixe_n=0.9/Newton.edp`. Ils résolvent le problème
non couplé (`alpha = 0`) avec `beta = 200`, `mu0 = 50`, `n = 0.9` et
`epsilon = 10^-8`, puis calculent la température à partir de `w` et de `μ`.

### Point fixe

À l’itération `m`, le script calcule la viscosité à partir de la vitesse
connue, puis résout un problème linéaire :
$$
\mu^{m+1}=\mu_0
\left(|\nabla w^m|^2+\epsilon^2\right)^{(n-1)/2},
$$
$$
\int_\Omega\mu^{m+1}\nabla w^{m+1}\cdot\nabla v\,d\Omega
=\beta\int_\Omega v\,d\Omega.
$$
La nouvelle viscosité sert de coefficient dans le problème de vitesse suivant.
Le critère d’arrêt exige que les erreurs relatives sur `w` et `μ` soient
inférieures à `10^-6`, avec au plus `1000` itérations.

### Newton

Écrivons `s = |∇w|²`, `q = sqrt(s + epsilon²)` et
`F(w) = μ0 q^(n-1) ∇w`. La dérivée directionnelle dans la direction `h` est
$$
DF(w)[h]
=\mu_0q^{n-1}\nabla h
+\mu_0(n-1)q^{n-3}
(\nabla w\cdot\nabla h)\nabla w.
$$
Le second terme vient de la dérivation de la viscosité par rapport à `s` :
$$
\frac{d}{ds}\left[\mu_0(s+\epsilon^2)^{(n-1)/2}\right]
=\frac{\mu_0(n-1)}{2}(s+\epsilon^2)^{(n-3)/2}.
$$
Le facteur `2` de `d(|∇w|²)[h] = 2∇w·∇h` annule le dénominateur `2`.

Le code cherche la correction `h`, met à jour `w ← w + h` et résout
$$
\begin{aligned}
&\int_\Omega \mu_0q^{n-1}\nabla h\cdot\nabla v\\
&+\int_\Omega \mu_0(n-1)q^{n-3}
(\nabla w\cdot\nabla h)(\nabla w\cdot\nabla v)\\
&=\beta\int_\Omega v
-\int_\Omega\mu_0q^{n-1}\nabla w\cdot\nabla v.
\end{aligned}
$$
Les coefficients sont évalués avec la vitesse courante, donc chaque étape
est un problème linéaire pour `h`. Le script arrête lorsque
`||h||L2 / max(||w||L2, 10^-14) < 10^-6`, ou après `50` itérations.

Dans les deux scripts, la température est calculée ensuite avec
`Q = μ|∇w|²/κ`, les conditions `T = 0` sur `C1` et `T = 100` sur `D`,
et un flux nul sur `C2`.

## 4. Newton et point fixe sans continuation en `n`

`Newton_vs_pt_fixe_sans_continuation/Point_fixe_sans_cont.edp` et
`Newton_vs_pt_fixe_sans_continuation/Newton_sans_cont.edp` répètent les
résolutions pour `n = 1, 0.9, …, 0.1`. À chaque valeur de `n`, les deux
scripts réinitialisent `w` à zéro ; ils ne réutilisent donc pas la solution
de l’étape précédente. C’est le sens de « sans continuation » ici.

Le point fixe conserve la même formule que précédemment et utilise
`epsilon = 10^-8`, `beta = 200`, `mu0 = 50`, une tolérance `10^-6` et
au plus `1000` itérations. Newton conserve la dérivée et le système faibles
ci-dessus, avec au plus `50` itérations et la tolérance relative `10^-6`
sur la correction. La température est recalculée après chaque résolution
finale de `w`.

Le notebook rapporte, pour ses résultats, une convergence plus rapide de
Newton que du point fixe à `n = 0.9`, et un ralentissement des deux méthodes
quand `n` diminue. Ce sont des observations numériques de ces exécutions,
pas une garantie générale de convergence.

## 5. Problème couplé : point fixe et Newton

Dans les versions couplées, `μ` dépend de la température et de la vitesse :
$$
\mu(T,\nabla w)=\mu_0e^{-\alpha(T-T_0)}
\left(|\nabla w|^2+\epsilon^2\right)^{(n-1)/2}.
$$
Le terme source thermique utilise cette même viscosité et la vitesse courante.

### Point fixe par blocs

Les scripts
`Pb_couple/probleme_coup_sans_cont.edp`,
`Pb_couple_cont/probleme_coup_pf_cont.edp`,
`Old/Pb_couple_cont_exploration/probleme_coup_pf_cont_expl.edp`
et
`Pb_couple_pf_puis_newton/probleme_coup_pf_puis_n_cont.edp`
résolvent successivement les deux équations. À partir de `(w^m,T^m)`, ils
calculent
$$
\mu^m=\mu_0e^{-\alpha(T^m-T_0)}
\left(|\nabla w^m|^2+\epsilon^2\right)^{(n-1)/2},
$$
puis résolvent
$$
\int_\Omega\mu^m\nabla w^{m+1}\cdot\nabla v
=\beta\int_\Omega v.
$$
La température suivante est calculée avec la vitesse et la viscosité mises
à jour :
$$
\int_\Omega\nabla T^{m+1}\cdot\nabla v
-\int_\Omega\frac{\mu^m}{\kappa}
|\nabla w^{m+1}|^2v
-\int_{C_2}gv\,ds=0.
$$
`w`, `T` et `μ` sont ensuite remplacés par leurs nouvelles valeurs.

Les contrôles d’erreur du point fixe sont des normes `L2` relatives :
$$
\mathrm{err}_w=\frac{\|w^{m+1}-w^m\|}{\max(\|w^{m+1}\|,10^{-14})},
\quad
\mathrm{err}_T=\frac{\|T^{m+1}-T^m\|}{\max(\|T^m\|,10^{-14})},
\quad
\mathrm{err}_\mu=\frac{\|\mu^{m+1}-\mu^m\|}{\|\mu^m\|}.
$$
Les tolérances et le nombre maximal d’itérations varient selon le script.

### Newton en vitesse avec température figée

Les scripts
`Pb_couple/probleme_coup_newton_sans_cont.edp`,
`Pb_couple_cont/probleme_coup_newton_cont.edp`,
`Pb_couple_pf_puis_newton/probleme_coup_pf_puis_n_cont.edp`,
`Old/Pb_couple_cont_exploration/probleme_coup_newton_cont_expl.edp`
et
`Old/Pb_couple_incrément_beta/probleme_coup_newton_incr_beta.edp`
font une étape de Newton sur `w` en maintenant `T` fixe. Posons
$$
A_k=\mu_0e^{-\alpha(T^k-T_0)},\quad
q_k=\sqrt{|\nabla w^k|^2+\epsilon^2},\quad
\mu_k=A_kq_k^{n-1}.
$$
La dérivée par rapport à `s = |∇w|²` est
$$
\frac{\partial\mu}{\partial s}
=\frac{\mu_k(n-1)}{2q_k^2}.
$$
Le jacobien contient donc
$$
DF(w^k)[h]=\mu_k\nabla h+
\frac{\mu_k(n-1)}{q_k^2}
(\nabla w^k\cdot\nabla h)\nabla w^k.
$$
Le problème résolu par les scripts est
$$
\begin{aligned}
&\int_\Omega\mu_k\nabla h\cdot\nabla v
+\int_\Omega\frac{\mu_k(n-1)}{q_k^2}
(\nabla w^k\cdot\nabla h)(\nabla w^k\cdot\nabla v)\\
&=\beta\int_\Omega v
-\int_\Omega\mu_k\nabla w^k\cdot\nabla v,
\qquad w^{k+1}=w^k+h.
\end{aligned}
$$
Le dénominateur `|∇w|² + epsilon²` dans le code est exactement `q_k²`.
Après la correction de vitesse, le code résout le problème linéaire en
température, puis réutilise cette température dans l’itération de Newton
suivante. Il s’agit d’une méthode par blocs, et non d’un Newton monolithique
sur `(w,T)` : la dérivée de `μ` par rapport à `T` n’est pas incluse dans
le jacobien en `w`.

### Paramètres et comportement des variantes couplées

- `Pb_couple/probleme_coup_sans_cont.edp` : point fixe, `n = 0.1`,
  `alpha` de `0` à `0.2` par pas de `0.01`. Le script conserve `w` et `T`
  entre les valeurs successives de `alpha` ; malgré son nom, il effectue
  donc une continuation en `alpha`.
- `Pb_couple/probleme_coup_newton_sans_cont.edp` : Newton, `n = 0.2`,
  `alpha` de `0` à `0.04` par pas de `0.001`. `w`, `T` et `TNext` sont
  remis à zéro à chaque valeur d’alpha : il n’y a pas de continuation.
- `Pb_couple_cont/probleme_coup_pf_cont.edp` : point fixe, `n = 0.2`,
  `alpha` de `0` à `0.2` par pas de `0.001`, avec réutilisation de l’état
  précédent.
- `Pb_couple_cont/probleme_coup_newton_cont.edp` : Newton, `n = 0.2`,
  `alpha` de `0` à `0.04` par pas de `0.001`, avec réutilisation de
  `(w,T)` entre les valeurs successives.

Les paramètres des scripts dits « sans continuation » ne sont pas identiques
entre point fixe et Newton ; ces fichiers ne constituent donc pas une
comparaison à paramètres strictement égaux. Le notebook indique que le point
fixe est plus robuste mais lent lorsque `alpha` augmente, et que Newton peut
échouer pour des valeurs d’alpha trop grandes.

## 6. Continuation et méthode hybride

### Point fixe puis Newton

`Pb_couple_pf_puis_newton/probleme_coup_pf_puis_n_cont.edp` combine les
deux algorithmes pour `n = 0.4`. Pour chaque valeur d’alpha, il commence par
des itérations de point fixe jusqu’aux tolérances définies dans ce bloc, puis
passe à Newton en prenant le résultat obtenu comme point de départ. Après
chaque correction de vitesse de Newton, il recalcule la température.
L’alpha commence à `0.015` et augmente de `0.001`, avec réutilisation de
l’état d’une valeur à la suivante. La tolérance du point fixe est `10^-2` ;
celle de Newton est `10^-6`.

Le notebook décrit cette approche comme un moyen de profiter de la robustesse
du point fixe avant la convergence plus rapide de Newton. Il signale aussi
qu’elle ne permet pas d’atteindre tous les couples `(n, alpha)` essayés.

### Continuation adaptative en alpha (ancienne expérience)

`Old/Pb_couple_cont_exploration/probleme_coup_newton_cont_expl.edp` fait
une continuation de Newton avec `n = 0.6`, de `alpha = 0` à `0.2`.
Le pas commence à `0.005` et ne descend pas sous `10^-5`. Avant chaque essai,
le script limite la variation estimée de viscosité par
$$
\Delta\alpha\,\max_\Omega|T-T_0|\leq\log(1.5).
$$
Si Newton échoue ou si les erreurs augmentent quatre fois de suite, il
restaure le dernier état accepté et divise le pas par `1.5`. Il arrête la
continuation si l’échec persiste au pas minimal. Ce mécanisme de rejet et de
reprise est la différence principale avec les balayages d’alpha à pas fixe.

`Old/Pb_couple_cont_exploration/probleme_coup_pf_cont_expl.edp` est une
version point fixe à `n = 0.1`, avec `alpha` de `0` à `0.2` par pas de
`0.01`; elle conserve l’état entre les valeurs successives.

### Continuation en beta (ancienne expérience)

`Old/Pb_couple_incrément_beta/probleme_coup_newton_incr_beta.edp` fixe
`alpha = 0.1` et `n = 0.9`, puis fait varier le chargement :
$$
\beta_i=0.5\,i,\qquad i=0,\ldots,400,
$$
soit de `0` à `200`. Chaque résolution de Newton utilise l’état de la valeur
précédente de `beta`. L’équation de vitesse et son jacobien sont ceux de la
section Newton couplé ; la température est réactualisée à chaque itération.
Ce balayage progressif est une continuation en chargement, distincte de la
continuation en alpha.

La section « Movie » du README décrit des utilitaires de visualisation, et
non une autre formulation du problème ; elle n’ajoute donc pas de formule
à expliquer ici.
