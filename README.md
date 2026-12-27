# Projet QRM — Modélisation de la dépendance par copule

Projet réalisé en groupe de 4 dans le cadre du cours de QRM (Quantitative Risk Management).

## 📅 Échéances et consignes
- **Dépôt Moodle :** avant le **lundi 4 janvier 2027 à 23h59**
  - Support de présentation au format **PDF**
  - **Script R** reproductible
  - **Jeu de données** choisi (avec source citée)
- **Soutenance :** **mardi 5 janvier** et **mercredi 6 janvier 2027**
  - Durée : **8 minutes** au total (**2 minutes par membre**)

## 📁 Organisation du dépôt
```text
├── data/
│   ├── raw/              # Jeu de données brut (ne pas modifier)
│   └── processed/        # Données nettoyées & pseudo-observations
├── R/
│   ├── 01_exploratoire.R # Membre 1 : nettoyage, stats descriptives, dépendance empirique
│   ├── 02_marges.R       # Membre 2 : filtrage éventuel, marges, pseudo-observations
│   ├── 03_copules.R      # Membre 3 : choix, estimation & comparaison des copules
│   └── main.R            # Membre 4 : script maître (exécute 01 -> 02 -> 03)
├── outputs/
│   └── figures/          # Graphiques exportés pour les slides
└── slides/               # Support PDF final de la soutenance
