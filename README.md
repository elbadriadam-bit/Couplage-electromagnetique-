# Étude et simulation du couplage électromagnétique entre guides d’ondes de sections différentes

**Filière :** GSR1 – S1  
**Module :** M115 – Propagation électromagnétique  
**Étudiant :** EL BADRI ADAM - ELHAJI ABIR - NIHAD AYAOU - YASSER BEN ALLA                                         
**Année universitaire :** 2026–2027  

---

## 1. Présentation du projet

Ce dépôt regroupe le travail réalisé dans le cadre du mini-projet du module **M115 – Propagation électromagnétique** portant sur l’**étude et la simulation du couplage électromagnétique entre deux guides d’ondes de sections différentes**, en analysant l’influence de la fréquence de fonctionnement et du rapport des sections.

### Configurations étudiées
1. **Configuration 1 (`GOR–GOR`) :** deux guides d’ondes rectangulaires coaxiaux de sections différentes, étudiés sur le mode fondamental **$\text{TE}_{10}$**.
2. **Configuration 2 (`GOC–GOC`) :** deux guides d’ondes circulaires coaxiaux de sections différentes, étudiés sur le mode fondamental **$\text{TE}_{11}$**.

### Hypothèses de travail
* Guides parfaitement conducteurs (PEC) et remplis d’air ($\varepsilon_r = 1$, $\mu_r = 1$).
* Guides centrés sur le même axe de propagation avec une discontinuité brusque de section.
* Étude limitée au mode fondamental dans le domaine **monomode**.
* Conservation de l’énergie vérifiée ($\%P_r + \%P_t = 100\,\%$) avec discussion des limites de l’approximation monomode au voisinage de la discontinuité.

---

## 2. Grandeurs physiques et fonctionnalités

### Paramètres d’entrée
* Sélection du type de guide : **GOR–GOR** ou **GOC–GOC**.
* Fréquence de fonctionnement $f$.
* Dimensions géométriques des deux guides et rapport des sections $R_S$.

### Grandeurs calculées et affichées
* Fréquences de coupure ($f_c$) et plages monomodes.
* Constantes de propagation ($\beta$) et longueurs d’onde guidées ($\lambda_g$).
* Impédances d’onde ($Z_w$).
* Coefficients de réflexion et de transmission ($\Gamma$, $T$).
* Puissances réfléchie ($\%P_r$) et transmise ($\%P_t$) en pourcentage.
* Rapport d’ondes stationnaires (**ROS / VSWR**).

### Visualisations et indicateurs
* Cartes transversales des champs électrique ($\mathbf{E}$) et magnétique ($\mathbf{H}$) dans les deux guides.
* Carte longitudinale du champ électrique à travers la discontinuité avec animation temporelle et mise à jour interactive.
* Courbes des coefficients de réflexion et de transmission en fonction de la fréquence et du rapport des sections.
* Cartographie 2D de la puissance transmise en fonction de $(f, R_S)$.
* Indicateurs visuels de qualité du couplage : **Bon couplage**, **Couplage moyen**, **Mauvais couplage**.

---

## 3. Structure du dépôt

```text
.
├── README.md              # Documentation générale du projet
├── docs/                  # Étude théorique (L1), rapport (L5) et support de présentation (L6)
├── src/                   # Code source commenté et exécutable (L2 / L3)
│   ├── web/               # Prototype interactif web (HTML / CSS / JS)
│   └── python_or_matlab/  # Scripts / application de simulation numérique
└── results/               # Cartes des champs, animations et courbes caractéristiques (L4)
