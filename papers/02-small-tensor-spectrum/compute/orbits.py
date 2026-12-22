"""Complex concise 3x3x3 normal forms, up to GL and factor permutations.

Use families() for rates, and coefficients(row_id, a, b, c) for the tensor
itself. Nonzero parameters must obey the inequalities in main.tex, Section 7. Each
mixed representative adds a unit-coefficient nilpotent part. No imports.
"""


def triples(words):
    return [tuple(map(int,w)) for w in words.split()]


U = [triples(w) for w in ('000 111 222', '012 120 201', '021 210 102')]
N = {
    'N01': '012 021 102 111 120 200',
    'N02': '012 021 102 110 111 200',
    'N03': '002 011 020 101 112 200',
    'N04': '002 011 101 110 220',
    'N05': '002 020 021 110 201',
    'N06': '002 011 101 120 210',
    'N07': '002 011 020 101 210',
    'N08': '002 020 111 200',
    'N10': '002 011 020 101 110 200',
    'N11': '002 020 101 210',
    'N14': '002 010 021 100 201',
}
M = {
    'M21': '021 102',
    'M22': '021',
    'M31': '012 021 102 120',
    'M32': '012 021 102',
    'M34': '012 021',
    'M35': '012 120',
    'M37': '012',
    'M41': '002 020 111 200',
    'M42': '002 011 020 101 110 200',
    'M43': '000 111',
    'M44': '001 010 100',
    'M45': '000',
}


def coefficients(row_id, a, b, c):
    base = row_id.rstrip('ef')
    if base in N:
        return dict.fromkeys(triples(N[base]), 1)
    params = {'1': (a,b,c), '2': (a,b,0), '3': (a,0,0), '4': (0,a,-a)}[base[1]]
    coeff = {x:t for D,t in zip(U,params) if t != 0 for x in D}
    coeff.update(dict.fromkeys(triples(M.get(base,'')),1))
    return coeff


# Class numbers sorted first by size and then lexicographically by canonical support.
TIGHT = {'S3':1,'N08':2,'M37':3,'N11':4,'N14':5,'M34':6,'N07':7,
         'N04':8,'N06':9,'M35':10,'N10':11,'M32':12,'N01':13,
         'S2':14,'S4':14,'M22':15,'M45':15}
MINIMAL = {'S3','N08','N10','N14'}


def families():
    """Yield exact supports and proven border ranks. e: equal cubes; f: distinct."""
    for base in (*N, 'S1', 'S2', 'S3', 'S4', *M):
        kind = {'S':'Semisimple', 'M':'Mixed', 'N':'Nilpotent'}[base[0]]
        split = base in ('S1','S2','M21','M22')
        for suffix in ('e','f') if split else ('',):
            label = {'e':' (repeated cube)', 'f':' (distinct cubes)', '':''}[suffix]
            br = 3 if base in MINIMAL else (5 if suffix=='f' or base[1]=='4' else 4)
            yield dict(id=base+suffix, name=kind+' '+base[1:]+label,
                       support=sorted(coefficients(base,1,2,3)), tight=base in TIGHT,
                       nonzero=True, br=br)
