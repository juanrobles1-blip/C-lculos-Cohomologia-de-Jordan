
from sympy import (
    symbols, Eq, expand, simplify, Matrix,
    linear_eq_to_matrix, linsolve, latex
)
from itertools import product

# ============================================================
# 1. BASE DEL ÁLGEBRA
# ============================================================

# Base del cociente A = J / Fz. Los nombres eij representan las CLASES eij + Fz.
basis = ["e11", "e12", "e21", "e22"]

# Se conservan las 64 ternas del código original.
basis_triples = basis.copy()

# ============================================================
# 2. TABLA DE MULTIPLICACIÓN
# ============================================================

# Producto en el cociente: eij * ekl = delta(j,k) * eil.
# No se incluyen componentes en z dentro de este producto.
mult = {
    ("e11", "e11"): {"e11": 1},
    ("e11", "e12"): {"e12": 1},
    ("e11", "e21"): {},
    ("e11", "e22"): {},
    ("e12", "e11"): {},
    ("e12", "e12"): {},
    ("e12", "e21"): {"e11": 1},
    ("e12", "e22"): {"e12": 1},
    ("e21", "e11"): {"e21": 1},
    ("e21", "e12"): {"e22": 1},
    ("e21", "e21"): {},
    ("e21", "e22"): {},
    ("e22", "e11"): {},
    ("e22", "e12"): {},
    ("e22", "e21"): {"e21": 1},
    ("e22", "e22"): {"e22": 1},
}

# Acciones de las clases sobre el ideal M = Fz (M^2 = 0).
# Son las acciones heredadas de la tabla de J.
left_action = {"e11": 0, "e12": 0, "e21": 0, "e22": 1}
right_action = {"e11": 1, "e12": 0, "e21": 0, "e22": 0}

# ============================================================
# 3. VARIABLES SIMBÓLICAS (16 COEFICIENTES DE h: A x A -> Fz)
# ============================================================

alpha = {}

for a in basis:
    for b in basis:
        aa = a.replace("e", "")
        bb = b.replace("e", "")
        alpha[(a, b)] = symbols(f"a{aa}_{bb}")

variables = list(alpha.values())

# ============================================================
# 4. OPERACIONES AUXILIARES
# ============================================================

def clean(expr):
    return {
        k: simplify(v)
        for k, v in expr.items()
        if simplify(v) != 0
    }


def add_expr(expr1, expr2):
    result = expr1.copy()

    for k, v in expr2.items():
        result[k] = result.get(k, 0) + v

    return clean(result)


def scalar_mult(c, expr):
    return clean({
        k: c*v
        for k, v in expr.items()
    })


def left_mult(a, expr):
    # a (clase en A) actúa por la izquierda sobre un valor de M.
    return scalar_mult(left_action[a], expr)


def right_mult(expr, a):
    # a (clase en A) actúa por la derecha sobre un valor de M.
    return scalar_mult(right_action[a], expr)


def h(a, b):
    return {"z": alpha[(a, b)]}


# ============================================================
# 5. IDENTIDAD DE COCICLO
# ============================================================

def cocycle_identity(x, y, t):

    result = {}

    # 1) x h(y,t)
    result = add_expr(
        result, left_mult(x, h(y, t))
    )

    # 2) h(x,yt)
    for k, coeff in mult.get((y, t), {}).items():
        result = add_expr(
            result, scalar_mult(coeff, h(x, k))
        )

    # 3) t h(y,x)
    result = add_expr(
        result, left_mult(t, h(y, x))
    )

    # 4) h(t,yx)
    for k, coeff in mult.get((y, x), {}).items():
        result = add_expr(
            result, scalar_mult(coeff, h(t, k))
        )

    # 5) -h(x,y)t
    result = add_expr(
        result,
        scalar_mult(-1, right_mult(h(x, y), t))
    )

    # 6) -h(xy,t)
    for k, coeff in mult.get((x, y), {}).items():
        result = add_expr(
            result, scalar_mult(-coeff, h(k, t))
        )

    # 7) -h(ty,x)
    for k, coeff in mult.get((t, y), {}).items():
        result = add_expr(
            result, scalar_mult(-coeff, h(k, x))
        )

    # 8) -h(t,y)x
    result = add_expr(
        result,
        scalar_mult(-1, right_mult(h(t, y), x))
    )

    return clean(result)


# ============================================================
# 6. GENERACIÓN DE LAS 64 TERNAS
# ============================================================

all_equations = []
alpha_occurrences = {}
equation_cases = {}

for x, y, t in product(basis_triples, repeat=3):

    identity = cocycle_identity(x, y, t)

    print("=" * 70)
    print(f"x={x}, y={y}, t={t}")

    if not identity:
        print("Identidad: 0")
        continue

    for basis_elem, coeff in identity.items():

        expr = expand(coeff)

        if expr == 0:
            continue

        print(f"{expr}*{basis_elem} = 0")

        all_equations.append(Eq(expr, 0))

        # Guardar procedencia
        equation_cases.setdefault(expr, []).append(
            (x, y, t)
        )

        # Apariciones de variables
        for var in expr.free_symbols:

            alpha_occurrences.setdefault(var, []).append({
                "case": (x, y, t),
                "identity": f"{expr}*{basis_elem} = 0"
            })


# ============================================================
# 7. SISTEMA DE ECUACIONES
# ============================================================

print("\n" + "#" * 70)
print("SISTEMA DE ECUACIONES")
print("#" * 70)

for eq in all_equations:
    print(eq)

print("\nNúmero de ternas:", len(basis_triples)**3)
print("Ecuaciones no triviales:", len(all_equations))


# ============================================================
# 8. MATRIZ DEL SISTEMA
# ============================================================

expressions = [
    eq.lhs - eq.rhs
    for eq in all_equations
]

M, b = linear_eq_to_matrix(expressions, variables)

print("\n" + "#" * 70)
print("ANÁLISIS DEL SISTEMA")
print("#" * 70)

print("Número de variables:", len(variables))
print("Rango de la matriz:", M.rank())
print("Dimensión del núcleo:", len(variables) - M.rank())


# ============================================================
# 9. FORMA ESCALONADA REDUCIDA
# ============================================================

R, pivot_columns = M.rref()

free_columns = [
    j for j in range(len(variables))
    if j not in pivot_columns
]

free_variables = [
    variables[j] for j in free_columns
]

print("\nVariables libres:")

for var in free_variables:
    print(var)


# ============================================================
# 10. SOLUCIÓN EN VARIABLES ORIGINALES
# ============================================================

solution = {}

for j in free_columns:
    solution[variables[j]] = variables[j]

for i, j in enumerate(pivot_columns):

    expression = -sum(
        R[i, k] * variables[k]
        for k in free_columns
    )

    solution[variables[j]] = simplify(expression)

print("\n" + "#" * 70)
print("RELACIONES ENTRE LOS COEFICIENTES")
print("#" * 70)

for var in variables:
    print(Eq(var, solution[var], evaluate=False))


# ============================================================
# 11. PARAMETRIZACIÓN CON LAMBDAS
# ============================================================

lambdas = symbols(
    f"lambda1:{len(free_variables)+1}"
)

parameter_map = dict(zip(free_variables, lambdas))

param_solution = {}

for var in variables:

    param_solution[var] = simplify(
        solution[var].subs(parameter_map)
    )

print("\n" + "#" * 70)
print("PARÁMETROS LIBRES")
print("#" * 70)

for var, lam in parameter_map.items():
    print(f"{var} = {lam}")


# ============================================================
# 12. PARAMETRIZACIÓN COMPLETA DE h EN LAS CLASES
# ============================================================

print("\n" + "#" * 70)
print("PARAMETRIZACIÓN DE h")
print("#" * 70)

for a in basis:
    for b_elem in basis:

        coeff = param_solution[alpha[(a, b_elem)]]

        print(
            f"h({a},{b_elem}) = ({coeff})*z"
        )


# ============================================================
# 13. MATRIZ DE COEFICIENTES DE h EN LAS CLASES
# ============================================================

H = Matrix([
    [
        param_solution[alpha[(a, b_elem)]]
        for b_elem in basis
    ]
    for a in basis
])

print("\n" + "#" * 70)
print("MATRIZ DE h")
print("#" * 70)

print(H)

print("\nCódigo LaTeX de la matriz:")
print(latex(H))


# ============================================================
# 14. VERIFICACIÓN DE LA SOLUCIÓN
# ============================================================

residual = M * Matrix([
    param_solution[var]
    for var in variables
])

assert all(
    simplify(value) == 0
    for value in residual
)

print("\nVerificación correcta:")
print("Todos los coeficientes satisfacen el sistema.")


# ============================================================
# 15. APARICIONES DE CADA VARIABLE
# ============================================================

print("\n" + "#" * 70)
print("APARICIONES DE CADA VARIABLE")
print("#" * 70)

for var in variables:

    occurrences = alpha_occurrences.get(var, [])

    print("\n" + "=" * 70)
    print(f"VARIABLE: {var}")
    print("=" * 70)

    if not occurrences:
        print("No aparece en las ecuaciones.")
        continue

    for item in occurrences:

        x, y, t = item["case"]

        print(f"\nCaso: x={x}, y={y}, t={t}")
        print(item["identity"])

