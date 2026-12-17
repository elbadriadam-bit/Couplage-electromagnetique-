# WaveCouple — couplage électromagnétique entre guides d'ondes
 
Filière : GSR1 – S1                                                                      
Module : M115 – Propagation électromagnétique                                                                                 
Étudiant : EL BADRI ADAM - ELHAJI ABIR - NIHAD AYAOU - YASSER BEN ALLA                                                                      
Année universitaire : 2026–2027                                                                                                          

## Présentation du projet
 
Application web interactive (Python + Flask côté calcul, HTML/JavaScript + Plotly côté affichage) qui étudie
le raccordement brusque de deux guides d'ondes de sections différentes :
 
- **GOR – GOR** : guides rectangulaires, mode fondamental TE₁₀
- **GOC – GOC** : guides circulaires, mode fondamental TE₁₁
 
Elle calcule fréquences de coupure, constantes de propagation, longueurs d'onde guidées, impédances d'onde,
coefficients de réflexion/transmission, puissances en %, ROS, et trace les cartes de champs E et H
(sections transverses + plan longitudinal, avec animation), les courbes en fonction de f et de ρ = S₂/S₁,
la carte 2D de puissance transmise, les voyants bon / moyen / mauvais couplage et la comparaison GOR vs GOC.
 
## Contenu du dépôt
 
| Fichier | Rôle |
|---|---|
| `index.html` | Interface (page web) : commandes, voyants, cartes de champs, courbes, thème bleu nuit |
| `app.py` | Serveur Flask + moteur physique (raccordement modal avec modes évanescents) |
| `requirements.txt` | Bibliothèques Python nécessaires (`flask`, `numpy`, `scipy`) |
| `run.cmd` | Lancement en un double-clic sous Windows (crée `.venv`, installe, démarre, ouvre le navigateur) |
| `verification_fd.py` | Validation indépendante par volumes finis 2D |
| `.gitignore` | Fichiers à ne pas envoyer sur GitHub (`.venv`, caches…) |
 
## Lancer l'application
 
**Windows (le plus simple)** : double-cliquer sur `run.cmd`, puis le navigateur s'ouvre sur <http://127.0.0.1:5000>.
 
**À la main (Windows / macOS / Linux)**, dans le terminal de VS Code :
 
```bash
python -m venv .venv
# Windows :   .venv\Scripts\activate
# macOS/Linux: source .venv/bin/activate
pip install -r requirements.txt
python app.py
```
 
Puis ouvrir <http://127.0.0.1:5000>.
 
> L'interface charge Plotly, KaTeX et les polices depuis Internet (CDN) : une connexion est nécessaire à la première ouverture.
 
## Tests et validation
 
```bash
python app.py --selftest      # orthonormalité des modes, ρ = 1, bilan R+T=1, réciprocité, convergence
python verification_fd.py     # comparaison avec une résolution indépendante par volumes finis 2D
```
 
Résultats de référence (WR-90, 11 GHz) : écart de |Γ| avec les volumes finis d'environ 0,2 %, bilan énergétique
vérifié à la précision machine (~10⁻¹⁶).
 
## Modèle en bref
 
Raccordement modal (*mode matching*) en z = 0 : développement des champs sur la base complète des modes TE/TM de
chaque guide (modes évanescents inclus), continuité de **E** dans l'ouverture commune et de **H** dans l'ouverture,
champ nul sur la bride métallique. Hypothèses : conducteurs parfaits, air, guides coaxiaux, discontinuité abrupte,
excitation par le fondamental. Détails, seuils des voyants et limites : onglet **Modèle & validation** de l'application.
 
## Mettre le projet sur GitHub
 
```bash
git init
git add .
git commit -m "WaveCouple : couplage entre guides d'ondes"
git branch -M main
git remote add origin https://github.com/<votre-compte>/<votre-depot>.git
git push -u origin main
```
 
**Important** : GitHub Pages n'héberge que des pages statiques et ne peut pas exécuter `app.py`. Pour mettre le site en
ligne, utiliser un hébergeur Python (par exemple Render ou PythonAnywhere) :
 
- Build : `pip install -r requirements.txt gunicorn`
- Start : `gunicorn app:app`
 
Pour la démonstration orale (livrable L6), le plus fiable reste de lancer l'application en local avec `run.cmd`.
 
