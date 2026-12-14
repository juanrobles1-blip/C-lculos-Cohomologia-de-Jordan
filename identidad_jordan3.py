from itertools import product
from sympy import Matrix, symbols, expand, simplify, linear_eq_to_matrix, latex

# ============================================================
# 1. BASE Y TABLA DE MULTIPLICACION
# ============================================================
# Los simbolos eij representan las clases eij + Fz en A = J/Fz.
basis = ['e11', 'e12', 'e21', 'e22']
basis_quadruples = basis.copy()

# Producto del cociente A (sin componentes en z).
mult = {
    ('e11','e11'): {'e11': 1},
    ('e11','e12'): {'e12': 1},
    ('e12','e21'): {'e11': 1},
    ('e12','e22'): {'e12': 1},
    ('e21','e11'): {'e21': 1},
    ('e21','e12'): {'e22': 1},
    ('e22','e21'): {'e21': 1},
    ('e22','e22'): {'e22': 1},
}

# Acciones heredadas de J sobre M=Fz; M^2=0.
# Estos productos NO pertenecen al producto interno del cociente.
mult[('e22','z')] = {'z': 1}
mult[('z','e11')] = {'z': 1}

# Solo 16 incognitas: h : A x A -> Fz.
alpha = {
    (a,b): symbols(f"a{a.replace('e','')}_{b.replace('e','')}")
    for a in basis for b in basis
}
variables = list(alpha.values())

# ============================================================
# 2. OPERACIONES BILINEALES
# ============================================================
def clean(expr):
    return {k: expand(v) for k,v in expr.items() if expand(v) != 0}

def basis_expr(a):
    return {a: 1}

def add_expr(*expressions):
    result = {}
    for expr in expressions:
        for k,v in expr.items():
            result[k] = result.get(k,0) + v
    return clean(result)

def scalar_mult(c, expr):
    return clean({k:c*v for k,v in expr.items()})

def multiply(expr1,expr2):
    result = {}
    for a,ca in expr1.items():
        for b,cb in expr2.items():
            for k,v in mult.get((a,b),{}).items():
                result[k] = result.get(k,0) + ca*cb*v
    return clean(result)

def h(expr1,expr2):
    """Extension bilineal h: A x A -> Fz."""
    # Los argumentos de h deben pertenecer a A, nunca contener z.
    assert all(a in basis for a in expr1), f"Primer argumento fuera de A: {expr1}"
    assert all(b in basis for b in expr2), f"Segundo argumento fuera de A: {expr2}"
    coeff = sum(
        ca*cb*alpha[(a,b)]
        for a,ca in expr1.items()
        for b,cb in expr2.items()
    )
    return clean({'z':coeff})

# ============================================================
# 3. FUNCIONES F Y G
# ============================================================
def F(x,y,u,t):
    X,Y,U,T = map(basis_expr,(x,y,u,t))
    result = {}
    for A,B in ((X,U),(U,X)):
        AB = multiply(A,B)
        result = add_expr(
            result,
            multiply(multiply(h(A,B),Y),T),
            multiply(h(AB,Y),T),
            h(multiply(AB,Y),T)
        )
    return result

def G(x,y,u,t):
    X,Y,U,T = map(basis_expr,(x,y,u,t))
    YT = multiply(Y,T)
    result = {}
    for A,B in ((X,U),(U,X)):
        AB = multiply(A,B)
        result = add_expr(
            result,
            multiply(h(A,B),YT),
            multiply(AB,h(Y,T)),
            h(AB,YT)
        )
    return result

def total_identity(x,y,u,t):
    return add_expr(
        F(x,y,u,t), F(t,y,u,x), F(x,y,t,u),
        scalar_mult(-1,G(x,y,u,t)),
        scalar_mult(-1,G(t,y,u,x)),
        scalar_mult(-1,G(x,y,t,u))
    )

# ============================================================
# 4. EVALUAR LAS 256 CUADRUPLAS DE CLASES EN A
# ============================================================
all_equations = []
alpha_occurrences = {v:[] for v in variables}
nonzero_cases = 0
for x,y,u,t in product(basis_quadruples,repeat=4):
    identity = total_identity(x,y,u,t)
    print('='*75)
    print(f'Caso: x={x}, y={y}, u={u}, t={t}')
    if not identity:
        print('Identidad: 0')
        continue
    nonzero_cases += 1
    for basis_elem,coeff in identity.items():
        expr = expand(coeff)
        print(f'({expr})*{basis_elem} = 0')
        all_equations.append(expr)
        for var in expr.free_symbols:
            alpha_occurrences[var].append(((x,y,u,t),expr,basis_elem))

# ============================================================
# 5. MATRIZ, RANGO Y VARIABLES LIBRES
# ============================================================
# La matriz elimina automaticamente ecuaciones redundantes.
M,_ = linear_eq_to_matrix(all_equations,variables)
R,pivot_columns = M.rref()
free_columns = [j for j in range(len(variables)) if j not in pivot_columns]
free_variables = [variables[j] for j in free_columns]
rank = len(pivot_columns)
dimension = len(free_columns)

print('\n'+'#'*75)
print('RESUMEN DEL SISTEMA DE JORDAN')
print('#'*75)
print('Cuadruplas evaluadas:',len(basis_quadruples)**4)
print('Cuadruplas con identidad no nula:',nonzero_cases)
print('Ecuaciones no triviales:',len(all_equations))
print('Incognitas:',len(variables))
print('Nota: eij denota la clase eij + Fz.')
print('Rango:',rank)
print('Dimension del espacio de soluciones:',dimension)
print('Variables libres:',free_variables)

# ============================================================
# 6. SOLUCION EN TERMINOS DE LAS ALPHAS LIBRES
# ============================================================
solution = {variables[j]:variables[j] for j in free_columns}
for i,j in enumerate(pivot_columns):
    solution[variables[j]] = simplify(-sum(
        R[i,k]*variables[k] for k in free_columns
    ))

print('\n'+'#'*75)
print('TODAS LAS RELACIONES ENTRE COEFICIENTES ALPHA')
print('#'*75)
for var in variables:
    print(f'{var} = {solution[var]}')

# ============================================================
# 7. MATRIZ DE h, EN ALPHAS ORIGINALES
# ============================================================
H = Matrix([[solution[alpha[(a,b)]] for b in basis] for a in basis])
print('\n'+'#'*75)
print('MATRIZ DE h (FILAS Y COLUMNAS EN ORDEN DE basis)')
print('#'*75)
print(H)
print('\nMATRIZ EN LATEX:')
print(latex(H))

# ============================================================
# 8. COMPROBACION SIMBOLICA
# ============================================================
vector = Matrix([solution[var] for var in variables])
assert all(simplify(value)==0 for value in M*vector)
print('\nVerificacion: todas las ecuaciones se satisfacen.')

# ============================================================
# 9. APARICIONES DE CADA COEFICIENTE
# ============================================================
print('\n'+'#'*75)
print('APARICIONES DE CADA VARIABLE')
print('#'*75)
for var in variables:
    print('\n'+'='*75)
    print('VARIABLE:',var)
    if not alpha_occurrences[var]:
        print('No aparece en las ecuaciones.')
    for (x,y,u,t),expr,basis_elem in alpha_occurrences[var]:
        print(f'Caso: x={x}, y={y}, u={u}, t={t}')
        print(f'({expr})*{basis_elem} = 0')
