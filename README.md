# <div align="center">🌊 WaveCouple</div>

<div align="center">

**Application interactive de simulation du couplage electromagnetique dans les guides d'ondes**

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![Flask](https://img.shields.io/badge/Flask-3.x-000000?logo=flask&logoColor=white)](https://flask.palletsprojects.com/)
[![NumPy](https://img.shields.io/badge/NumPy-1.26%2B-013243?logo=numpy&logoColor=white)](https://numpy.org/)
[![SciPy](https://img.shields.io/badge/SciPy-1.11%2B-8CAAE6?logo=scipy&logoColor=white)](https://scipy.org/)

[![License](https://img.shields.io/badge/License-Academic-blueviolet)](#license)
[![Status](https://img.shields.io/badge/Status-Active-success)](#)
[![Interface](https://img.shields.io/badge/Interface-Web-orange)](#demarrage-rapide)

</div>

---

## 📖 A propos

**WaveCouple** est une application web interactive developpee dans le cadre du module **M115 — Propagation electromagnetique**.

Elle etudie numeriquement le **raccordement brusque de deux guides d'ondes de sections differentes** et permet de visualiser les phenomenes de propagation, reflexion, transmission et couplage modal.

Le moteur physique est implemente en Python avec une methode de **raccordement modal**. L'interface, realisee en HTML, CSS et JavaScript, propose des visualisations Plotly dynamiques et interactives.

---

## 🧠 Guides pris en charge

| Guide | Section | Mode fondamental |
|:---:|:---:|:---:|
| **GOR** | Rectangulaire | TE₁₀ |
| **GOC** | Circulaire | TE₁₁ |

---

## ✨ Fonctionnalites

### ⚡ Analyse electromagnetique
- Frequences de coupure
- Constantes de propagation
- Longueurs d'onde guidees
- Impedances d'onde
- Coefficients de reflexion et de transmission
- Puissances transmises et reflechies
- Rapport d'ondes stationnaires (**ROS**)
- Classification du couplage : bon, moyen ou mauvais

### 📊 Visualisation interactive
- Cartes des champs électriques **E**
- Cartes des champs magnetiques **H**
- Sections transverses du guide
- Plans longitudinaux
- Animation du champ
- Courbes selon la frequence
- Courbes selon le rapport des sections ρ = S₂/S₁
- Carte 2D de la puissance transmise
- Comparaison GOR / GOC

### 🔬 Validation scientifique
- Controle du bilan énergétique R + T
- Controle de la reciprocite
- Controle de l'orthonormalite des modes
- Continuite pour une section identique (ρ = 1)
- Resolution independante par volumes finis 2D

---

## 🖥️ Apercu de l'application

<div align="center">

> L'application utilise une interface sombre, responsive et interactive, organisee autour d'un panneau de parametres et d'une zone de visualisation scientifique.

</div>

---

## 🚀 Demarrage rapide

### Prerequis

- **Python 3.10 ou superieur**
- **pip**
- Navigateur web moderne
- Connexion Internet pour charger les bibliotheques CDN lors du premier usage

### Option 1 — Windows : lancement en un clic

Double-cliquez sur :

```text
run.cmd
```

Le script crée automatiquement l'environnement virtuel, installe les dépendances, démarre Flask et ouvre l'application dans le navigateur.

### Option 2 — Windows, macOS ou Linux

```bash
# 1. Creer un environnement virtuel
python -m venv .venv

# 2. Activer l'environnement virtuel
# Windows :
.venv\Scripts\activate

# macOS / Linux :
source .venv/bin/activate

# 3. Installer les dependances
pip install -r requirements.txt

# 4. Demarrer l'application
python app.py
```

Puis ouvrez :

```text
http://127.0.0.1:5000
```

---

## 🧪 Tests et validation

### Self-tests integres

```bash
python app.py --selftest
```

Les contrôles vérifient notamment :

- l'orthonormalite des modes ;
- le cas limite ρ = 1 ;
- le bilan énergétique R + T = 1 ;
- la reciprocité ;
- la convergence numerique.

### Validation par volumes finis

```bash
python verification-fd.py
```

Cette méthode indépendante compare les résultats du raccordement modal à une résolution numérique 2D par volumes finis.

---

## ⚙️ Principe de calcul

Le raccordement modal utilise une decomposition des champs dans la base des modes propres des guides.

### Hypotheses

- conducteurs parfaits ;
- guide rempli d'air ;
- guides parfaitement coaxiaux ;
- discontinuite brusque en `z = 0` ;
- excitation par le mode fondamental ;
- modes evanescents inclus dans le modele.

### Formulation

Au niveau de la discontinuité :

1. les champs électriques sont décomposés sur les modes de chaque guide ;
2. le champ électrique est rendu continu dans l'ouverture commune ;
3. le champ est annulé sur la bride métallique ;
4. la continuité du champ magnétique est imposée par projection ;
5. les coefficients réfléchis et transmis sont reconstruits à partir des amplitudes modales.

Pour le guide incident `1` et le guide transmis `2`, les grandeurs principales sont définies par :

* **Puissance réfléchie :** $R = |\Gamma|^2$
* **Puissance transmise :** $T = |S_{21}|^2$
* **Rapport d’ondes stationnaires :** $\text{ROS} = \frac{1 + |\Gamma|}{1 - |\Gamma|}$


Les détails de convergence, les limites du modèle et les seuils utilisés pour les voyants sont disponibles dans l'onglet **Modèle & validation** de l'application.

---

## 🗂️ Structure du projet

```text
Couplage-electromagnetique-
├── app.py                  # Serveur Flask et moteur electromagnetique
├── index.html              # Interface web interactive
├── requirements.txt        # Dependances Python
├── run.cmd                 # Lanceur automatique pour Windows
├── verification-fd.py      # Validation independente par volumes finis
├── .gitignore              # Fichiers exclus du depot
└── README.md               # Documentation du projet
```

---

## 🛠️ Technologies utilisees

| Domaine | Technologies |
|:---|:---|
| Serveur | Python, Flask |
| Calcul scientifique | NumPy, SciPy |
| Interface | HTML5, CSS3, JavaScript |
| Graphiques | Plotly.js |
| Formules scientifiques | KaTeX |
| Outils | Python venv, pip |

---

## 🌐 Publication en ligne

GitHub Pages ne peut pas exécuter `app.py`, car il héberge uniquement des contenus statiques.

Pour publier l'application sur un service Python, utilisez par exemple Render ou PythonAnywhere avec :

```text
Build : pip install -r requirements.txt gunicorn
Start : gunicorn app:app
```

Pour une demonstration locale ou une présentation orale, le lancement via `run.cmd` reste le mode le plus simple.

---

## 👥 Equipe

<div align="center">

| Filiere | Module | Année universitaire |
|:---:|:---:|:---:|
| GSR1 — S1 | M115 — Propagation electromagnetique | 2026–2027 |

</div>

**Etudiants :**

- EL BADRI ADAM
- ELHAJI ABIR
- NIHAD AYAOU
- YASSER BEN ALLA
https://crispy-space-system-vpwxrjgwqvv5hp7qw-5000.app.github.dev/
---

## 📌 Licence

Projet académique développé à des fins d'apprentissage, de simulation et de validation pédagogique.

---

<div align="center">

### ⚡ WaveCouple — Visualiser, calculer, comprendre

**Propagation électromagnétique — Guides d'ondes — Couplage modal**

</div>
