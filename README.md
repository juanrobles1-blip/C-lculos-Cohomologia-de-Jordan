# C-lculos-Cohomologia-de-Jordan
# Cálculos del segundo grupo de cohomología de un álgebra de Jordan no conmutativa de dimensión cinco

Este repositorio contiene los códigos desarrollados en Python para los cálculos computacionales realizados en el estudio del segundo grupo de cohomología de un álgebra de Jordan no conmutativa de dimensión cinco.

Los programas permiten determinar las relaciones que deben satisfacer los coeficientes de la aplicación bilineal asociada a una extensión, mediante la imposición de las identidades que definen la estructura considerada.

## 1. Cálculo asociado a la ley flexible

**Archivo:** `Leyflexible3.py`

Este programa implementa las condiciones derivadas de la ley flexible. Para ello, evalúa la identidad sobre las ternas de elementos de la base del álgebra cociente y construye el sistema de ecuaciones lineales correspondiente.

Posteriormente, determina el rango de la matriz asociada, las variables libres y las relaciones entre los coeficientes de la aplicación bilineal.

**Resultados:** `Resultados_de_la_identidad_flexible_cociente.pdf`.

## 2. Cálculo asociado a la identidad de Jordan

**Archivo:** `identidad_jordan3.py`

Este programa implementa las condiciones derivadas de la identidad de Jordan. Evalúa la identidad sobre las cuádruplas de elementos de la base del álgebra cociente y obtiene el sistema de ecuaciones lineales que deben satisfacer los coeficientes de la aplicación bilineal.

A partir de este sistema, calcula el rango de la matriz, las variables libres, las relaciones entre los coeficientes y la parametrización correspondiente.

**Resultados:** `Resultados_de_la_identidad_Jordan_cociente.pdf`.

## 3. Herramientas computacionales

Los programas fueron desarrollados en Python y utilizan las siguientes bibliotecas:

- **SymPy:** para el cálculo simbólico, la construcción y reducción de matrices y la resolución de sistemas de ecuaciones lineales.
- **itertools:** para generar las combinaciones de elementos de la base.

Para ejecutar los programas se requiere instalar SymPy:

```bash
pip install sympy
```

Posteriormente, los archivos pueden ejecutarse mediante:

```bash
python Leyflexible3.py
python identidad_jordan3.py
```

## 4. Alcance de los cálculos

Los programas documentan los procedimientos computacionales empleados para obtener las restricciones asociadas a la ley flexible y a la identidad de Jordan. Los resultados de ambos procedimientos constituyen parte del desarrollo utilizado en la determinación del espacio de cociclos y el cálculo del segundo grupo de cohomología.
