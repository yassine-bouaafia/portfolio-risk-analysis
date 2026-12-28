# Analyse du risque d'un portefeuille multi-actifs

Étude de cas : une cliente fictive confie 1 000 000 € à un cabinet de gestion de patrimoine et souhaite ajouter des crypto-actifs. Cet ajout augmente-t-il ou réduit-il son risque ? Six configurations de portefeuille sont comparées avec le bêta, la volatilité, la VaR et l'Expected Shortfall.

Projet de groupe, Master Statistique et Économie du Risque, Université Paris Nanterre (décembre 2026).

## Question
Le bêta suffit-il pour mesurer le risque d'un portefeuille qui contient des crypto-actifs ?

## Données et méthode
- 759 jours de cotation (1er décembre 2023 au 27 novembre 2026) : CAC 40, quatre actions du CAC 40 (TotalEnergies, LVMH, BNP Paribas, Air Liquide), obligations d'État de la zone euro, Bitcoin, Ethereum
- Options (call LVMH, put CAC 40) reconstituées par Black-Scholes, faute d'historique public de prix d'options
- Bêta par la formule Cov/Var et par régression (résultats identiques), avec R², intervalle de confiance et statistique t
- Volatilité, décomposition risque de marché / risque spécifique
- VaR normale, historique et Cornish-Fisher (99 %, 1 et 10 jours) et Expected Shortfall
- Backtesting de la VaR avec le test de Kupiec

## Résultats principaux
- Plus la part de crypto augmente, plus le bêta baisse (0,47 à 0,37), alors que la volatilité et la VaR augmentent au-delà de 5 %
- 98 à 99 % du risque des crypto-actifs est spécifique : le bêta ne le capte pas
- Portefeuille recommandé : 51 % actions, 40 % obligations, 5 % crypto, 2 % call, 2 % put
  - VaR 99 % à 10 jours : 43 100 €, bêta : 0,44, volatilité annualisée : 9,6 %
- La VaR normale sous-estime le risque d'un portefeuille 100 % actions non couvert (22 700 € contre 30 900 € en Cornish-Fisher)

## Limites
Période courte avec un seul épisode de stress (avril 2025), options valorisées à volatilité constante, règle de la racine du temps pour passer de 1 à 10 jours. Prolongement naturel : un modèle GARCH.

## Outils
R (base), Excel

## Ma contribution
Projet réalisé en groupe de trois. J'ai réalisé l'analyse de bout en bout : extraction des données, script R (bêtas, volatilités, VaR, Expected Shortfall, backtesting de Kupiec), construction et comparaison des six portefeuilles, et rédaction du rapport.

## Fichiers
- `projet_mathfi.R` : script complet (Black-Scholes, bêtas, régressions, VaR, ES, backtesting, graphiques)
- `extraction_donnees.R` : récupération des cours sur Yahoo Finance (package quantmod)
- `resultats_mathfi/` : tableaux et graphiques produits par le script

## Reproduire
1. Lancer `extraction_donnees.R` pour créer `donnees_projet_mathfi.csv` (les données ne sont pas redistribuées ici)
2. Lancer `projet_mathfi.R` dans le même dossier : les résultats sont écrits dans `resultats_mathfi/`
