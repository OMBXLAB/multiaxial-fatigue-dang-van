import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from post_noeuds import ENTETE, MateriauDangVan, calculer, lire_export
from src.dang_van import evaluer_dang_van


class TestsNoeuds(unittest.TestCase):
    materiau = MateriauDangVan(220, 130)

    def test_limites_alternees(self):
        for composante, limite in [(0, 220), (3, 130)]:
            v = np.eye(6)[composante] * limite
            ligne = calculer({1: -v}, {1: v}, self.materiau)[0]
            self.assertAlmostEqual(ligne[5], 1)
            grille = evaluer_dang_van([-v, v], self.materiau, 3, 8, 4)
            self.assertAlmostEqual(ligne[4], grille.contrainte_equivalente)

    def test_pression_et_ordre_des_lignes(self):
        p = np.array([60, 60, 60, 0, 0, 0])
        nul = np.zeros(6)
        lignes = calculer({2: nul, 1: p}, {1: -p, 2: nul}, self.materiau)
        self.assertEqual(lignes[0][:4], (1, "A", 60, 0))
        self.assertAlmostEqual(lignes[0][4], 60 * self.materiau.a)
        self.assertTrue(np.isinf(lignes[1][5]))

    def test_cisaillement_moyen_retire(self):
        v = np.eye(6)[4]
        ligne = calculer({2: 40*v}, {2: 100*v}, self.materiau)[0]
        self.assertAlmostEqual(ligne[3], 30)

    def test_noeud_manquant(self):
        with self.assertRaises(ValueError):
            calculer({1: np.zeros(6)}, {2: np.zeros(6)}, self.materiau)

    def test_lecture(self):
        with TemporaryDirectory() as dossier:
            fichier = Path(dossier) / "export.txt"
            valide = "42.0;1;2;3;4;5;6\n"
            fichier.write_text(ENTETE + "\n" + valide)
            np.testing.assert_equal(lire_export(fichier)[42], np.arange(1, 7))
            for erreur in [valide * 2, valide.replace("6", "nan"), "42;3;4", ""]:
                fichier.write_text(ENTETE + "\n" + erreur)
                with self.assertRaises(ValueError):
                    lire_export(fichier)
