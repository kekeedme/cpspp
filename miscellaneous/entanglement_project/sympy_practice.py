"""This file will contain some practince with sympy"""

import sympy as sp

# defining the basic variables we wish to use and performing simple factoring
x, y, z = sp.symbols("x y z")
fact1 = sp.factor(x**2 - 1)
fact2 = sp.factor(x**2 + 2 * x + 1)
print(fact1)
print(fact2)

# substitution
new_express = (x**2 + 2 * x + 1).subs(x, z**4)
fact3 = sp.factor(new_express)
print(fact3)

# Taking derivatives
primitive = x**3
first_dev = sp.diff(primitive)
second_dev = sp.diff(primitive, x, 2)
print(first_dev, second_dev)

# Indefinite integrals
print(sp.integrate(x**2))
# Definite integrals
print(
    sp.integrate(x**2, (x, y, z))
)  # Will evaluate the integral symbolically from y to z

# Solving systems of equations
# suppose we have 2x + y = 1 as the first and x-y = 3 as the second
equa1 = sp.Eq(2 * x + y, 1)
equa2 = sp.Eq(x - y, 3)
point = sp.solve([equa1, equa2], (x, y))
print(point)

# Defining matrices
mat = sp.Matrix([[1, 2], [3, 4]])
print(mat)
# print(sp.latex(mat)) # gets the latex code
print(mat.det())  # gets the determinant
print(mat.inv())  # gets the inverse

# ODEs
# suppose we have the second order differential equation d**2f(t)/dt**2= f(t)
func = sp.Function("f")
time = sp.symbols("t")
odiff_eq = sp.Eq(func(time).diff(time, time), func(time))
solution = sp.dsolve(odiff_eq, func(time))
print(solution)
