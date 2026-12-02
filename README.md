# identify
Inverse symbolic identification

Retrouver une constante à partir de sa valeur décimale s'appelle l'**identification symbolique inverse**. L'outil standard est un **algorithme de relation entière** : LLL (Lenstra–Lenstra–Lovász) ou PSLQ (PSLQ est celui de Ferguson et Bailey).
Cet algorithme est à portée limitée. Pour une version plus puissante et plus complète, tournez-vous vers le projet https://github.com/NJdevPro/Plouffe-Inverter.

**Principe.** On choisit une constante candidate $c$, par exemple $\pi^4$. On cherche ensuite des entiers $(a, b, d)$ petits tels que

$$a\ x + b\ c + d \approx 0$$

à la précision des données. Pour cela, on construit un réseau de vecteurs entiers : chaque vecteur combine un vecteur unité et $\mathrm{round}(10^{15}\cdot\text{valeur})$. Si une relation à petits coefficients existe, elle correspond à un vecteur très court de ce réseau, et LLL le trouve en temps polynomial.

**Le programme** (fichier `identify.py`) :
- il implémente LLL en arithmétique rationnelle exacte ;
- mpmath ne sert qu'à calculer les constantes avec 50 chiffres ;
- il essaie une liste de constantes : $\pi^k$, $\zeta(3)$, $\zeta(5)$, $\ln 2$, Catalan, $\gamma$, $e$, $\sqrt2$, etc. ;
- il classe les résultats par complexité, mesurée par le nombre de chiffres des coefficients ;
- il rejette les relations dont les coefficients sont trop gros, car elles sont presque sûrement fortuites.

**Usage**
```
python3 identify.py 1.014678031604201
  x ≈ pi^4/96   (écart 8.9e-15, complexité 2.3)

0.7853981633974483  →  pi/4
1.2020569031595942  →  zeta(3)
1.234567891234567   →  aucune forme close trouvée
```
Le dernier cas montre que le filtre écarte bien les fausses identifications.

- **Précision.** Une relation n'est crédible que si ses coefficients utilisent nettement moins de chiffres que la donnée. Avec 16 chiffres, on peut identifier $\pi^4/96$, mais pas une combinaison de cinq constantes.
- **Base de constantes.** L'algorithme ne trouve que ce qui est dans sa liste. Pour un résultat comme $\pi^4/96$, on peut aussi l'appeler directement avec `mpmath.identify(pi**4/96, ['pi', 'e'])`, qui utilise PSLQ et retourne `(pi**4)/(2**5*3)`.

```
>>> import mpmath as mp
>>> from identify import identifier as id

>>> id(4.236068)
x = 4.236068   (7 chiffres significatifs)

  x ≈ phi^3                        = 4.2360679774997896964   (écart 2.3e-8, complexité 0.6)
  x ≈ 2*phi + 1                    = 4.2360679774997896964   (écart 2.3e-8, complexité 1.1)
  x ≈ 2*phi^2 - 1                  = 4.2360679774997896964   (écart 2.3e-8, complexité 1.1)
  x ≈ phi^6/4 - 1/4                = 4.2360679774997896964   (écart 2.3e-8, complexité 1.3)
  x ≈ 2*phi^4/3 - 1/3              = 4.2360679774997896964   (écart 2.3e-8, complexité 1.4)
>>> mp.pi**4/96
mpf('1.0146780316041920545462534655073449088513290174238064')
>>> id('1.0146780316041920545462534655073449088513290174238064')
x = 1.0146780316041920545462534655073449088513290174238064   (53 chiffres significatifs)

  x ≈ pi^4/96                      = 1.0146780316041920545   (écart 0.0, complexité 2.3)

```
