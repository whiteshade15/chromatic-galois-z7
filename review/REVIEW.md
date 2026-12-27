# Relecture indépendante : graphe G à 328575 sommets, Gal(P(G,q)) ≅ Z/7Z

Statuts : **[P]** prouvé ici (papier et/ou script de ce dossier) ; **[C]** cité et lu ; **[S]** supposé.
Aucun fichier de `mine/` ou `search/` n'a été lu ni utilisé.

**Verdict : CONFIRMÉ.** Pour le graphe G défini dans `ENONCE.md` à partir de `solution.json`,
P(G,q) = Π_{a=0}^{17450} (q−a)^{m_a} · f(q) avec des exposants m_a ≥ 1 et f le septique donné,
irréductible et de groupe de Galois cyclique d'ordre 7. Aucun défaut mathématique n'a été trouvé.

## 1. Formule de recollement [P]

Données : une clique u_1..u_k, un sommet v non adjacent aux u_j, des graphes à deux terminaux H_j
de terminaux (v,u_j) non adjacents, d'intérieurs disjoints. Il n'y a pas d'autre arête.
Pour q couleurs, soit A_j (resp. B_j) le nombre d'extensions à l'intérieur de H_j d'une coloration
fixée des terminaux de même couleur (resp. de couleurs distinctes). Ces nombres ne dépendent pas
des couleurs choisies, car on peut permuter les couleurs.

Preuve. On colore d'abord la clique : il y a (q)_k façons, avec des couleurs toutes distinctes.
Ensuite on colore v, qui n'a aucun voisin parmi les u_j. Deux cas :
- la couleur de v est égale à celle de u_j pour un j (au plus un j, car les couleurs des u sont distinctes).
  Le bloc j donne alors A_j et les autres blocs B_i. La contribution est Σ_j A_j Π_{i≠j} B_i ;
- la couleur de v est l'une des q−k autres couleurs. Tous les blocs donnent B_i, d'où (q−k) Π_i B_i.

Les intérieurs sont disjoints, et leurs seuls voisins hors d'eux-mêmes sont v et u_j. Les extensions
se font donc indépendamment, bloc par bloc. On obtient
P_G = (q)_k [ (q−k) Π B_i + Σ_j A_j Π_{i≠j} B_i ] = (q)_k Π_j B_j · ( q + Σ_j (R_j − 1) ), avec R_j = A_j/B_j.
L'égalité vaut pour tout entier q ≥ 0, donc comme identité de fractions rationnelles. ∎
Elle coïncide avec le Lemme 10, (2.6), de Qin–Zhang arXiv:2612.25865 [C, lu dans le PDF].
Les formules (2.3) et (2.4) de l'article donnent le même R que la forme close ci-dessous.

## 2. Blocs [P] (`blocks.py`)

Un bloc [c0,S] a un intérieur I = K_{c0} ∨ (⊔_p K_{p−1−c0}), et chaque sommet de I est adjacent à v et à u.
On a donc A = P(I,q−1) et B = P(I,q−2), avec P(I,x) = (x)_{c0} Π_p (x−c0)_{p−1−c0}.
On en tire R = (q−1)/(q−1−c0) · Π_p (q−1−c0)/(q−p).

Méthode indépendante sur graphe explicite : pour chacun des 30 types de bloc, le script construit
littéralement H, puis H/st et H+st. Il calcule un ordre par MCS et vérifie que c'est un ordre
d'élimination parfait (test de Golumbic), ce qui prouve que les deux graphes sont cordaux. Il en déduit
P = Π(q − d_i), puis A = P(H/st)/q et B = P(H+st)/(q(q−1)). Le résultat est égal à la forme close
pour les 30 types. La méthode par blocs a aussi été vérifiée en comptant toutes les colorations de
7 petits blocs (q = 1..6), y compris des blocs avec c0 > 0, |S| ≥ 2 et un C_p vide.
Contrôles sur les données : les entrées de S sont distinctes et min(p−1−c0) = 1, donc aucun C_p n'est vide dans G.

## 3. Assemblage exact [P] (`assemble.py`, PARI via cypari2)

- K = Σm = 17451. Le nombre de sommets 1 + K + Σ m·|I| vaut 328575, ce qui confirme la valeur annoncée.
- On réduit chaque R_j. Le PPCM D des dénominateurs vaut Π_{p∈{2,65,76,126,244,994}} (q−p), de degré 6.
  Le numérateur N = qD + Σ m_j (a_j·D/b_j − D) est unitaire de degré 7, et **N = f exactement**.
- Partie linéaire : L = (q)_K · Π B_j^{m_j} / D. On a vérifié que D divise Π B_j.
  Les racines de L sont les entiers 0..17450, toutes de multiplicité ≥ 1.
- deg P_G = deg L + 7 = 328575, égal au nombre de sommets.
- Contrôle croisé : la forme factorisée est égale à l'évaluation directe en rationnels exacts de
  (q)_K Π B (q + Σ(R−1)) pour q = 1000, 20000 et 400000.

## 4. Galois de f [P] (`galois.py`)

1. polisirreducible(f) : f est irréductible.
2. Normalité : f se scinde en 7 facteurs linéaires sur Q[x]/(f). Le corps de rupture est donc le corps
   de décomposition, de degré 7, et son groupe d'ordre 7 est Z/7Z. Cet argument se suffit à lui-même.
3. polgalois (méthode des résolvantes) : C(7).
4. nfisisom(f, polsubcyclo(29,7)) est non nul, donc Q(α) est le sous-corps de degré 7 de Q(ζ_29).
   Discriminant du corps : 29^6.
5. disc(f) est un carré.
6. Pour les premiers non ramifiés parmi les 3000 premiers, les types de Frobenius observés sont
   uniquement 1^7 (434 fois) et 7 (2559 fois).
7. p est totalement décomposé si et seulement si p^4 ≡ 1 mod 29, sans aucune exception.

Toutes les racines de f sont réelles, entre 32.5 et 391.8, ce qui est cohérent avec un corps cyclique
de degré impair, donc totalement réel. Tous les autres facteurs de P_G sont linéaires sur Q. Le corps
de décomposition de P_G est donc celui de f, et **Gal(P_G) ≅ Z/7Z** [P].

## 5. Petites instances [P] (`small_instance.py`)

Le script construit littéralement G pour 5 instances de 10 à 13 sommets, avec des blocs c0 > 0,
|S| ≥ 2 et des répétitions m = 2. Il calcule P(G) par énumération des partitions en stables,
P = Σ a_k (q)_k. Le résultat est identique au pipeline formule pour les 5 instances.
(Un bug dans **mon** constructeur de polynômes PARI, une matrice d'une ligne lue comme un vecteur,
a été détecté par ce test puis corrigé. Il ne concernait pas l'auteur.)

## 6. Attaques et points faibles

- Graphe simple : oui. Il n'y a pas de boucle, v n'est adjacent à aucun u (assertion), et les
  intérieurs sont disjoints. G est connexe. G/st ne crée pas de boucle, car v et u ne sont pas adjacents.
- Ambiguïtés de l'énoncé : ENONCE ne précise pas que les entrées de S doivent être distinctes ni que
  p−1−c0 ≥ 0. Les deux conditions sont vérifiées par les données, donc c'est sans effet.
  « K_{c0} ∨ C_p » s'entend sans arête entre C_p différents. C'est la lecture retenue, et elle est
  validée par la brute force.
- Question de Morgan : 2611.37797 (Table 1 et p. 6) indique Z/7Z comme « — » (non réalisé) pour les
  polynômes chromatiques, au sens du polynôme entier, et rattache ce cas à [17, Problem 2] [C, lu].
  Le présent G réalise le groupe pour le polynôme entier, avec un graphe connexe.
- **Point le plus faible** : la nouveauté. Je n'ai pas vérifié qu'aucun travail antérieur ou
  contemporain ne règle déjà n = 7 [S]. Qin–Zhang (16/12/2026) ne parle pas de Galois.
  Côté mathématique, la seule dépendance logicielle est PARI (factor, polisirreducible, nffactor).
  Elle est atténuée par plusieurs arguments indépendants : normalité, résolvantes, sous-corps
  cyclotomique et statistiques de Frobenius. L'arithmétique exacte est confirmée par l'évaluation
  en Fractions.

## Relancer

```
sh review/run_all.sh     # ~2,5 min au total ; nécessite pip install cypari2
```
