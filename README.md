# Fatigue multiaxiale — critère de Dang Van

Comment repérer les nœuds les plus sollicités à partir de deux calculs par éléments finis ?
Ce projet Python lit deux exports de contraintes nodales de SOLIDWORKS Simulation,
calcule un indicateur de fatigue à grand nombre de cycles et classe les nœuds.
Un second exemple traite un historique complet de traction–torsion déphasée.

![Diagramme de Dang Van pour six nœuds synthétiques](resultats/dang_van.png)

**Lecture du diagramme.** Chaque point représente un nœud à son état critique.
Sur les six nœuds fictifs, seul le **103** dépasse la droite. Son amplitude de
cisaillement (127,28 MPa) est inférieure à la limite en torsion (130 MPa),
mais la traction hydrostatique (+93,33 MPa) ajoute 25,45 MPa à l’indicateur.
On obtient **152,73 MPa**, soit un facteur de **0,851**.
[Consulter le classement complet](resultats/noeuds.csv).

## Reproduire les deux exemples

Depuis la racine du dépôt, avec Python 3.10 ou ultérieur :

```bash
python -m pip install -r requirements.txt
python post_noeuds.py etat_A.txt etat_B.txt --flexion 220 --torsion 130
python exemple.py
python -m unittest discover -s tests -v
```

Les deux fichiers fournis sont synthétiques. Le premier calcul produit
`resultats/noeuds.csv` et `resultats/dang_van.png`. Pour analyser d’autres
données, choisir un dossier distinct avec `--sortie mon_calcul`.

## Du calcul EF au diagramme

[Le lecteur Python](post_noeuds.py) prend en entrée deux fichiers texte issus
du format d’export nodal par API, un par état. Il ne pilote pas SOLIDWORKS.
Exemple de début de fichier (contraintes en MPa) :

```text
resultats : tenseur contrainte aux noeuds : num noeud, Sx; Sy; Sz; Txy; Tyz; Txz
101;-160;0;0;0;0;0
102;0;0;0;-115;0;0
```

Les lignes sont appariées par numéro de nœud. Les doublons, les valeurs non
finies et les ensembles de nœuds différents sont refusés. Vérifier en amont
que le maillage, le repère, les unités et le lissage des contraintes sont
identiques. Les identifiants seuls ne garantissent pas cette correspondance.
Un même matériau est appliqué à tous les nœuds traités.

### Modèle à deux états

On suppose un aller-retour linéaire A → B → A dans l’espace des tenseurs.
La contrainte hydrostatique est positive en traction. Avec les limites
d’endurance en flexion et torsion alternées, on pose :

$$
p=\frac{\mathrm{tr}(\boldsymbol{\sigma})}{3},\qquad
a=3\frac{\tau_{-1}}{\sigma_{-1}}-\frac{3}{2},\qquad b=\tau_{-1}.
$$

Après retrait de la demi-somme des extrêmes, les tenseurs alternés aux deux
états valent $\pm S$. L’amplitude maximale de cisaillement se déduit des
valeurs propres de **la demi-différence des tenseurs** :

$$
S=\frac{\boldsymbol{\sigma}_B-\boldsymbol{\sigma}_A}{2},\qquad
\tau_a=\frac{\lambda_{\max}(S)-\lambda_{\min}(S)}{2}.
$$

Le cisaillement alterné en valeur absolue est maximal aux extrémités et
la contribution hydrostatique est linéaire. Aucun balayage angulaire
n’est nécessaire pour ce trajet :

$$
E=\tau_a+\max(a p_A,a p_B),\qquad E\leq b.
$$

Le facteur $b/E$ pour $E>0$ correspond à une multiplication uniforme des
deux tenseurs, précharge comprise. Pour $E\leq0$, le programme affiche
`inf` par convention. En cas d’égalité, l’état A est retenu.
Ce facteur ne prédit pas le nombre de cycles avant rupture.

### Traction–torsion déphasée

Deux instantanés ne permettent pas de reconstruire un trajet déphasé.
[Le second exemple](exemple.py) utilise 361 instants sur un cycle et
[une recherche discrète](src/dang_van.py) sur les normales et les directions
tangentielles. Pour chaque orientation, le cisaillement résolu est centré
sur la demi-somme de ses extrema. On maximise ensuite sa valeur absolue
augmentée de $a p(t)$ sur les instants et orientations.

Le résultat dépend de la finesse des deux discrétisations. Cette approximation
par directions ne constitue pas une résolution générale de l’adaptation
mésoscopique pour les trajets non proportionnels.

## Vérifications et limites

Les [tests](tests) retrouvent un facteur égal à 1 aux limites alternées
de flexion et de torsion, avec les deux méthodes. Ils vérifient notamment
le cisaillement nul sous chargement hydrostatique et le retrait d’un
cisaillement moyen constant. Les essais portent sur des données synthétiques.

Avant d’interpréter un maximum nodal, examiner la convergence du maillage,
les singularités locales et la représentativité des limites d’endurance
(état de surface, taille, température et durée de vie visée).

**Oumar MBENGUE** — Génie mécanique, calcul par éléments finis et programmation scientifique.

## English summary

This Python project ranks finite element nodes using a Dang Van fatigue
indicator. It reads two text exports of nodal stresses and uses the principal
values of the alternating stress tensor for a linear loading path. A separate
example evaluates a full out-of-phase tension–torsion cycle using discretised
orientations. Both examples use synthetic data.
