"""
Retrouver une forme close (ex. pi^4/96) à partir d'une valeur décimale.

Principe : recherche de relation entière (« integer relation »).
Pour une valeur x et une constante candidate c (pi^k, zeta(3), ln 2, ...),
on cherche des entiers (a, b, d) petits tels que
        a*x + b*c + d*1 ≈ 0      (à la précision des données)
On en déduit x = -(b*c + d)/a.

L'algorithme utilisé est LLL (Lenstra-Lenstra-Lovász), implémenté ici
en arithmétique rationnelle exacte. mpmath ne sert qu'à calculer les
constantes avec beaucoup de chiffres.
"""
from fractions import Fraction
from decimal import Decimal
import math
import sys
import mpmath as mp

mp.mp.dps = 50


# ---------------------------------------------------------------- LLL ---
def lll(B, delta=Fraction(3, 4)):
    """Réduction LLL d'une base (liste de vecteurs entiers), exacte."""
    B = [list(v) for v in B]
    n = len(B)
    dot = lambda u, v: sum(Fraction(a) * b for a, b in zip(u, v))

    def gram_schmidt():
        Bs, mu = [], [[Fraction(0)] * n for _ in range(n)]
        for i in range(n):
            v = [Fraction(a) for a in B[i]]
            for j in range(i):
                mu[i][j] = dot(B[i], Bs[j]) / dot(Bs[j], Bs[j])
                v = [a - mu[i][j] * b for a, b in zip(v, Bs[j])]
            Bs.append(v)
        return Bs, mu

    Bs, mu = gram_schmidt()
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):            # réduction de taille
            q = round(mu[k][j])
            if q:
                B[k] = [a - q * b for a, b in zip(B[k], B[j])]
                Bs, mu = gram_schmidt()
        if dot(Bs[k], Bs[k]) >= (delta - mu[k][k-1]**2) * dot(Bs[k-1], Bs[k-1]):
            k += 1                                # condition de Lovász OK
        else:
            B[k], B[k-1] = B[k-1], B[k]           # échange
            Bs, mu = gram_schmidt()
            k = max(k - 1, 1)
    return B


def relation_entiere(valeurs, chiffres):
    """Cherche des entiers c_i petits avec sum c_i * valeurs[i] ≈ 0.

    Base du réseau : e_i (identité) suivi de round(N * valeurs[i]).
    Un vecteur court du réseau réduit donne la relation.
    """
    N = 10 ** chiffres
    n = len(valeurs)
    base = [[int(i == j) for j in range(n)] + [int(mp.nint(N * valeurs[i]))]
            for i in range(n)]
    return lll(base)[0][:n]


# ----------------------------------------------------- identification ---
def constantes():
    """Constantes sans dimension fréquentes en physique.

    Les puissances rationnelles simples sont inutiles à lister : la relation
    a*x + b*c + d = 0 trouve déjà tout x = (p/q)*c + r/s.
    """
    pi, ln2, mpf = mp.pi, mp.log(2), mp.mpf
    c = {}

    # --- pi et dérivés (intégrales gaussiennes, angles solides, Stefan...)
    c["pi"] = pi
    for k in range(2, 7):
        c[f"pi^{k}"] = pi ** k
    c["1/pi"] = 1 / pi
    c["1/pi^2"] = 1 / pi ** 2
    c["sqrt(pi)"] = mp.sqrt(pi)
    c["pi^(3/2)"] = pi ** 1.5
    c["sqrt(2*pi)"] = mp.sqrt(2 * pi)
    c["1/sqrt(pi)"] = 1 / mp.sqrt(pi)
    c["pi*sqrt(2)"] = pi * mp.sqrt(2)
    c["pi*sqrt(3)"] = pi * mp.sqrt(3)
    c["pi^2*sqrt(3)"] = pi ** 2 * mp.sqrt(3)

    # --- logarithmes et exponentielle
    c["e"] = mp.e
    c["1/e"] = 1 / mp.e
    c["e^2"] = mp.e ** 2
    c["ln 2"] = ln2
    c["ln 3"] = mp.log(3)
    c["ln pi"] = mp.log(pi)
    c["ln(2*pi)"] = mp.log(2 * pi)
    c["ln^2 2"] = ln2 ** 2
    c["ln(1+sqrt(2))"] = mp.log(1 + mp.sqrt(2))
    c["pi*ln 2"] = pi * ln2
    c["pi^2*ln 2"] = pi ** 2 * ln2

    # --- racines algébriques
    c["sqrt(2)"] = mp.sqrt(2)
    c["sqrt(3)"] = mp.sqrt(3)
    c["sqrt(5)"] = mp.sqrt(5)
    c["2^(1/3)"] = mp.cbrt(2)
    c["2^(1/6)"] = mpf(2) ** (mpf(1) / 6)  # minimum du potentiel de Lennard-Jones
    c["Phi"] = mp.phi  # nombre d'or

    # --- fonction zêta (Bose-Einstein, Fermi-Dirac, Debye, Planck, QED)
    c["zeta(3)"] = mp.zeta(3)
    c["zeta(5)"] = mp.zeta(5)
    c["zeta(7)"] = mp.zeta(7)
    c["pi^2*zeta(3)"] = pi ** 2 * mp.zeta(3)
    c["zeta(3/2)"] = mp.zeta(1.5)  # condensation de Bose-Einstein
    c["zeta(5/2)"] = mp.zeta(2.5)

    # --- autres constantes classiques
    c["gamma"] = mp.euler  # Euler-Mascheroni
    c["Catalan"] = mp.catalan
    c["Gamma(1/4)"] = mp.gamma(mpf(1) / 4)
    c["Gamma(1/3)"] = mp.gamma(mpf(1) / 3)
    c["Gamma(1/4)^2"] = mp.gamma(mpf(1) / 4) ** 2
    c["Glaisher"] = mp.glaisher
    c["Omega"] = mp.lambertw(1).real  # W(1), Lambert
    c["Li4(1/2)"] = mp.polylog(4, mpf(1) / 2)  # QED, moment magnétique g-2
    c["Cl2(pi/3)"] = mp.clsin(2, pi / 3)  # constante de Gieseking

    # --- zéros de fonctions spéciales (modes de cavités, membranes, WKB)
    c["j01"] = mp.besseljzero(0, 1)  # 1er zéro de J0 (membrane circulaire)
    c["j11"] = mp.besseljzero(1, 1)  # 1er zéro de J1
    c["|a1|"] = -mp.airyaizero(1)  # 1er zéro d'Airy (puits triangulaire)

    # --- rayonnement du corps noir (loi de Wien)
    c["x_Wien_lambda"] = 5 + mp.lambertw(-5 * mp.exp(-5)).real  # loi de Wien en longueur d'onde, 4.965...
    c["x_Wien_nu"] = 3 + mp.lambertw(-3 * mp.exp(-3)).real  # loi de Wien en fréquence, 2.821...

    # --- physique statistique, chaos, cristaux
    c["Madelung_NaCl"] = mpf("1.74756459463318219063621203554439")
    c["delta_Feigenbaum"] = mpf("4.66920160910299067185320382046620161725818557747577")
    c["alpha_Feigenbaum"] = mpf("2.50290787509589282228390287321821578638127137672715")
    c["Laplace_limit"] = mpf("0.66274341934918158097474209710925290705623354911502")  # limite de Laplace (équation de Kepler)

    # --- constantes mesurées (CODATA 2022) : seulement ~10 chiffres exacts,
    #     identifiables seulement si x a été calculé avec la même valeur.
    c["alpha"] = 1 / mpf("137.035999177")  # constante de structure fine
    c["m_p/m_e"] = mpf("1836.152673426")

    return c


def identifier(texte, max_resultats=5, extra=None):
    """extra : dict {nom: valeur} de constantes supplémentaires, ex.
    identifier(x, extra={"zeta(9)": mp.zeta(9)})  -- sans modifier le fichier."""
    # Un float passé directement donnerait, via Decimal(float), son
    # développement binaire exact (~53 chiffres « fantômes »). repr()
    # donne la plus courte écriture décimale qui le représente.
    if isinstance(texte, float):
        texte = repr(texte)
    texte = str(texte).strip()
    x = mp.mpf(texte)
    # nombre de chiffres significatifs fournis -> précision exploitable
    d = Decimal(texte)
    sig = len(d.as_tuple().digits)
    tol = mp.mpf(10) ** (d.adjusted() - sig + 1)   # ~ dernier chiffre
    chiffres = sig - 1

    candidats = []
    base = constantes()
    for nom, v in (extra or {}).items():
        base[nom] = mp.mpf(v) if not isinstance(v, mp.mpf) else v
    for nom, c in base.items():
        a, b, k = relation_entiere([x, c, mp.mpf(1)], chiffres)
        if a == 0 or (b == 0 and k == 0):
            continue
        if a < 0:
            a, b, k = -a, -b, -k
        approx = -(b * c + k) / a
        if abs(approx - x) > 10 * tol:
            continue
        # complexité = nombre de chiffres des coefficients
        cplx = sum(math.log10(abs(v) + 1) for v in (a, b, k))
        if cplx > 0.6 * chiffres:          # trop gros => sûrement fortuit
            continue
        candidats.append((cplx, formater(a, b, k, nom), approx))

    candidats.sort()
    print(f"x = {texte}   ({sig} chiffres significatifs)\n")
    if not candidats:
        print("Aucune forme close trouvée dans la base de constantes.")
    for cplx, f, approx in candidats[:max_resultats]:
        print(f"  x ≈ {f:<28} = {mp.nstr(approx, 20)}   "
              f"(écart {mp.nstr(abs(approx - x), 2)}, complexité {cplx:.1f})")


def formater(a, b, k, nom):
    # x = (-b*c - k)/a, simplifié en fractions
    termes = []
    fb, fk = Fraction(-b, a), Fraction(-k, a)
    if fb:
        num, den = fb.numerator, fb.denominator
        n2 = f"({nom})" if any(ch in nom for ch in "*/+") else nom
        t = nom if abs(num) == 1 and den == 1 else (
            n2 if abs(num) == 1 else f"{abs(num)}*{n2}")
        if den != 1:
            t += f"/{den}"
        termes.append(("-" if num < 0 else "+", t))
    if fk:
        termes.append(("-" if fk < 0 else "+", str(abs(fk))))
    s = "".join(f" {sg} {t}" for sg, t in termes).strip()
    return s[2:] if s.startswith("+ ") else s


if __name__ == "__main__":
    identifier(sys.argv[1] if len(sys.argv) > 1 else "1.014678031604201")
