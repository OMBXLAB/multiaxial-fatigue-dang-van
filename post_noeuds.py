"""Calcul nodal pour un aller-retour linéaire entre deux états de contrainte."""
import argparse
import csv
from decimal import Decimal, InvalidOperation
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from src.dang_van import MateriauDangVan, contrainte_hydrostatique, voigt_vers_tenseur

ENTETE = "resultats : tenseur contrainte aux noeuds : num noeud, Sx; Sy; Sz; Txy; Tyz; Txz"


def lire_export(chemin):
    """Lit les contraintes en MPa ; accepte les identifiants écrits comme 42.0."""
    donnees = {}
    with Path(chemin).open(encoding="utf-8-sig") as fichier:
        if fichier.readline().strip() != ENTETE:
            raise ValueError(f"{chemin} : en-tête ou ordre des composantes incorrect")
        for ligne, texte in enumerate(fichier, 2):
            if not texte.strip():
                continue
            champs = texte.strip().split(";")
            try:
                numero = Decimal(champs[0])
                valeurs = np.array(champs[1:], dtype=float)
            except (ValueError, InvalidOperation) as erreur:
                raise ValueError(f"{chemin}:{ligne} : nombre invalide") from erreur
            if not numero.is_finite() or numero <= 0 or numero != numero.to_integral_value():
                raise ValueError(f"{chemin}:{ligne} : numéro de nœud invalide")
            if len(valeurs) != 6 or not np.isfinite(valeurs).all():
                raise ValueError(f"{chemin}:{ligne} : six contraintes finies attendues")
            if numero in donnees:
                raise ValueError(f"{chemin}:{ligne} : nœud {numero} en double")
            donnees[int(numero)] = valeurs
    if not donnees:
        raise ValueError(f"{chemin} : aucun nœud")
    return donnees


def calculer(etat_a, etat_b, materiau):
    """Maximum exact du modèle à cisaillement résolu centré sur un segment."""
    if etat_a.keys() != etat_b.keys():
        raise ValueError("Les deux exports doivent contenir les mêmes nœuds.")
    numeros = sorted(etat_a)
    a, b = (voigt_vers_tenseur([etat[i] for i in numeros]) for etat in (etat_a, etat_b))
    # Le tenseur alterné vaut ±(B-A)/2 aux extrémités.
    principales = np.linalg.eigvalsh((b - a) / 2)
    tau = (principales[:, 2] - principales[:, 0]) / 2
    pressions = np.stack([contrainte_hydrostatique(a), contrainte_hydrostatique(b)])
    indices = np.argmax(materiau.a * pressions, axis=0)
    p = pressions[indices, np.arange(len(numeros))]
    equivalent = tau + materiau.a * p
    facteur = np.divide(materiau.b, equivalent, out=np.full_like(tau, np.inf),
                        where=equivalent > 0)
    lignes = zip(numeros, np.array(["A", "B"])[indices], p, tau, equivalent, facteur)
    return sorted(lignes, key=lambda ligne: -ligne[4])


def exporter(lignes, materiau, dossier):
    dossier.mkdir(parents=True, exist_ok=True)
    with (dossier / "noeuds.csv").open("w", newline="", encoding="utf-8") as fichier:
        sortie = csv.writer(fichier, delimiter=";")
        sortie.writerow(["noeud", "etat", "p_MPa", "tau_a_MPa", "indicateur_MPa", "facteur"])
        sortie.writerows(lignes)

    numeros, _, p, tau, indicateur, _ = zip(*lignes)
    marge = max(10, 0.15 * np.ptp(p))
    x = np.linspace(min(0, min(p)) - marge, max(0, max(p)) + marge)
    seuil = materiau.b - materiau.a * x
    fig, ax = plt.subplots(figsize=(8, 4.6), layout="constrained")
    ax.fill_between(x, 0, seuil, where=seuil >= 0, color="#e4f5f1")
    ax.plot(x, seuil, color="#233755", label="Limite de Dang Van")
    couleurs = ["#bf4029" if e > materiau.b else "#00766c" for e in indicateur]
    ax.scatter(p, tau, c=couleurs, s=45, zorder=3)
    if len(lignes) <= 20:
        for i, xp, yp in zip(numeros, p, tau):
            ax.annotate(str(i), (xp, yp), xytext=(6, 4), textcoords="offset points")
    ax.set(xlabel="Contrainte hydrostatique à l’état critique [MPa]",
           ylabel="Amplitude de cisaillement [MPa]", xlim=(x[0], x[-1]),
           ylim=(0, 1.2 * max(max(tau), max(seuil))),
           title=f"Dang Van  |  Cycle linéaire A → B → A  •  Nœud critique : {numeros[0]}")
    ax.grid(alpha=0.18)
    ax.legend(loc="lower left")
    fig.savefig(dossier / "dang_van.png", dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("etat_a", type=Path)
    parser.add_argument("etat_b", type=Path)
    parser.add_argument("--flexion", type=float, required=True, help="Limite alternée en MPa")
    parser.add_argument("--torsion", type=float, required=True, help="Limite alternée en MPa")
    parser.add_argument("--sortie", type=Path, default=Path("resultats"))
    args = parser.parse_args()
    materiau = MateriauDangVan(args.flexion, args.torsion)
    lignes = calculer(lire_export(args.etat_a), lire_export(args.etat_b), materiau)
    exporter(lignes, materiau, args.sortie)
    i, etat, _, _, e, f = lignes[0]
    print(f"Nœud {i}, état {etat} : indicateur = {e:.2f} MPa ; facteur = {f:.3f}")


if __name__ == "__main__":
    main()
