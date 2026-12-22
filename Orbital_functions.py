'''
Orbital Functions
- Defines orbitals for Type-I and Type-II quantum dots
- Calculates first and second derivatives for the gradient and Laplacian
- Provides finite-difference tests for the derivatives
- Includes user input for system parameters, coordinates, and output selection
- Ensures valid inputs and handles exceptions for undefined derivatives at the dot surface
- Supports polynomial and Pade forms for Type-II orbitals
- Uses Horner's method for efficient polynomial evaluation and derivative calculation
'''

import numpy as np
from scipy.special import j0, j1, jv

# ------------------------------------------
# PARAMETERS
# ------------------------------------------

R = 1.0       # Radius of the quantum dot
A = 1.0       # Amplitude of the Bessel term
k = 2.4048255576957728 / R  # Wave number from the first zero of J0 (double precision)
# Reciprocal radius and its square, reused throughout the code
inv_R = 1.0 / R
inv_R2 = inv_R * inv_R

print ("Quantum dot radius R =", R)
print ("Wave number k =", k)

# Type 1 Variational parameters
b = [0.2, 0.1]

# Type-II parameters
d = 1.0       # Exponential decay parameter; must be positive

# Polynomial form
a_poly = [0.2, 0.1]

# Pade form
a_pade = [0.2]
b_pade = [0.3, 0.1]

# Non-negative coefficients ensure no extra nodes or denominator poles
if d <= 0:
    raise ValueError("d must be positive.")

if any(value < 0 for value in a_poly + a_pade + b_pade):
    raise ValueError("Type-II polynomial and Pade coefficients must be non-negative.")

# ------------------------------------------
# HORNER'S METHOD
# ------------------------------------------

def polynomial_value(z, coefficients):

    value = 0.0

    for coefficient in reversed(coefficients):
        value = value * z + coefficient

    return value


def polynomial_derivatives(z, coefficients):

    value = 0.0
    first = 0.0
    second = 0.0

    for coefficient in reversed(coefficients):

        # Update in this order: each line needs the previous values
        second = second * z + 2 * first
        first = first * z + value
        value = value * z + coefficient

    return value, first, second

# ------------------------------------------
# TYPE-I WAVEFUNCTION
# ------------------------------------------

def type_I_wavefunction(x, y):

    r = np.sqrt(x**2 + y**2)

    if r >= R:
        return 0.0

    u = 1 - (r * inv_R)**2

    polynomial = polynomial_value(u, [0.0, 0.0] + b)

    return A * j0(k * r) + polynomial


# ------------------------------------------
# TYPE II WAVEFUNCTION (PSI 1) - POLYNOMIAL FORM
# ------------------------------------------

def type_II_wavefunction1(x, y):

    r = np.sqrt(x**2 + y**2)

    if r <= R:
        return 0.0

    s = r - R

    F = polynomial_value(s, [1.0] + a_poly)

    return s * np.exp(-d * s) * F

# ------------------------------------------
# TYPE-II WAVEFUNCTION (PSI 2) - PADE
# ------------------------------------------

def type_II_wavefunction2(x, y):

    r = np.sqrt(x**2 + y**2)

    if r <= R:
        return 0.0

    s = r - R

    N = polynomial_value(s, [1.0] + a_pade)
    D = polynomial_value(s, [1.0] + b_pade)

    return s * np.exp(-d * s) * N / D

#------------------------------------------
# DERIVATIVES
#------------------------------------------
# TYPE I WAVEFUNCTION DERIVATIVES
#------------------------------------------
# 1. FIRST DERIVATIVE WRT r

def first_derivative(x, y):

    r = np.sqrt(x**2 + y**2)

    if r > R:
        return 0.0

    if r == R:
        raise ValueError("The radial derivative is undefined at r = R.")

    u = 1 - (r * inv_R)**2

    P, P_prime, P_second = polynomial_derivatives(u, [0.0, 0.0] + b)

    dpsi_dr = -A * k * j1(k * r)
    dpsi_dr += -2 * r * inv_R2 * P_prime

    return dpsi_dr

# ------------------------------------------
# 2. SECOND DERIVATIVE WRT r

def second_derivative(x, y):

    r = np.sqrt(x**2 + y**2)

    if r > R:
        return 0.0

    if r == R:
        raise ValueError("The second radial derivative is undefined at r = R.")

    u = 1 - (r * inv_R)**2

    P, P_prime, P_second = polynomial_derivatives(u, [0.0, 0.0] + b)

    # Bessel contribution: multiply by 0.5 instead of dividing by 2
    d2psi_dr2 = -0.5 * A * k**2 * (j0(k * r) - jv(2, k * r))

    # Form du/dr once, then square it for the polynomial contribution
    du_dr = -2 * r * inv_R2
    d2psi_dr2 += du_dr * du_dr * P_second - 2 * inv_R2 * P_prime

    return d2psi_dr2

# ------------------------------------------
#TYPE II WAVEFUNCTION DERIVATIVES
#------------------------------------------
# 1) POLYNOMIAL FORM, 2) PADE FORM
# ------------------------------------------
# 1a. FIRST DERIVATIVE WRT r

def first_derivative_type_II_1(x, y):

    r = np.sqrt(x**2 + y**2)

    if r < R:
        return 0.0

    if r == R:
        raise ValueError("The radial derivative is undefined at r = R.")

    s = r - R

    F, F_prime, F_second = polynomial_derivatives(s, [1.0] + a_poly)

    return np.exp(-d * s) * ((1 - d * s) * F + s * F_prime)


# ------------------------------------------
# 1b. SECOND DERIVATIVE WRT r

def second_derivative_type_II_1(x, y):

    r = np.sqrt(x**2 + y**2)

    if r < R:
        return 0.0

    if r == R:
        raise ValueError(
            "The second radial derivative is undefined at r = R.")

    s = r - R

    F, F_prime, F_second = polynomial_derivatives(s, [1.0] + a_poly)

    return np.exp(-d * s) * ((d**2 * s - 2 * d) * F + 2 * (1 - d * s) * F_prime + s * F_second)

#------------------------------------------
# 2a. FIRST DERIVATIVE WRT r (PADE FORM)

def first_derivative_type_II_2(x, y):

    r = np.sqrt(x**2 + y**2)

    if r < R:
        return 0.0

    if r == R:
        raise ValueError("The radial derivative is undefined at r = R.")

    s = r - R

    N, N_prime, N_second = polynomial_derivatives(
        s, [1.0] + a_pade)

    D, D_prime, D_second = polynomial_derivatives(s, [1.0] + b_pade)

    # Calculate the reciprocal denominator once
    inv_D = 1.0 / D

    F = N * inv_D

    F_prime = (N_prime - F * D_prime) * inv_D

    return np.exp(-d * s) * ((1 - d * s) * F + s * F_prime)

#------------------------------------------
# 2b. SECOND DERIVATIVE WRT r (PADE FORM)

def second_derivative_type_II_2(x, y):

    r = np.sqrt(x**2 + y**2)

    if r < R:
        return 0.0

    if r == R:
        raise ValueError(
            "The second radial derivative is undefined at r = R.")

    s = r - R

    N, N_prime, N_second = polynomial_derivatives(s, [1.0] + a_pade)

    D, D_prime, D_second = polynomial_derivatives(s, [1.0] + b_pade)

    # Calculate the reciprocal denominator once
    inv_D = 1.0 / D

    F = N * inv_D

    F_prime = (N_prime - F * D_prime) * inv_D

    # Reuse F and F_prime instead of dividing by powers of D
    F_second = (N_second - 2 * F_prime * D_prime - F * D_second) * inv_D

    return np.exp(-d * s) * ((d**2 * s - 2 * d) * F + 2 * (1 - d * s) * F_prime + s * F_second)


# ------------------------------------------
# GRADIENTS AND LAPLACIANS
# ------------------------------------------
# TYPE I
# ------------------------------------------
# 1. GRADIENT

def gradient_type_I(x, y):

    r = np.sqrt(x**2 + y**2)

    # The orbital is zero outside the dot
    if r > R:
        return np.array([0.0, 0.0])

    # The piecewise orbital is not differentiable at the surface
    if r == R:
        raise ValueError("The gradient is undefined at r = R.")

    # Circular symmetry gives zero gradient at the centre
    if r == 0:
        return np.array([0.0, 0.0])

    dpsi_dr = first_derivative(x, y)

    # Calculate the shared factor with one division
    radial_factor = dpsi_dr / r

    dpsi_dx = radial_factor * x
    dpsi_dy = radial_factor * y

    return np.array([dpsi_dx, dpsi_dy])


# ------------------------------------------
# 2. LAPLACIAN

def laplacian_type_I(x, y):

    r = np.sqrt(x**2 + y**2)

    # The orbital is zero outside the dot
    if r > R:
        return 0.0

    if r == R:
        raise ValueError("The Laplacian is undefined at r = R.")

    # At the centre, the 2D radial Laplacian tends to 2*psi''(0)
    if r == 0:
        return 2 * second_derivative(x, y)

    dpsi_dr = first_derivative(x, y)
    d2psi_dr2 = second_derivative(x, y)

    return d2psi_dr2 + dpsi_dr / r


# ------------------------------------------
# TYPE II - POLYNOMIAL FORM
# ------------------------------------------
# 1. GRADIENT

def gradient_type_II_1(x, y):

    r = np.sqrt(x**2 + y**2)

    # Type-II electrons are excluded from the dot
    if r < R:
        return np.array([0.0, 0.0])

    if r == R:
        raise ValueError("The gradient is undefined at r = R.")

    dpsi_dr = first_derivative_type_II_1(x, y)

    # Calculate the shared factor with one division
    radial_factor = dpsi_dr / r

    dpsi_dx = radial_factor * x
    dpsi_dy = radial_factor * y

    return np.array([dpsi_dx, dpsi_dy])


# ------------------------------------------
# 2. LAPLACIAN

def laplacian_type_II_1(x, y):

    r = np.sqrt(x**2 + y**2)

    if r < R:
        return 0.0

    if r == R:
        raise ValueError("The Laplacian is undefined at r = R.")

    dpsi_dr = first_derivative_type_II_1(x, y)
    d2psi_dr2 = second_derivative_type_II_1(x, y)

    return d2psi_dr2 + dpsi_dr / r


# ------------------------------------------
# TYPE II - PADE FORM
# ------------------------------------------
# 1. GRADIENT

def gradient_type_II_2(x, y):

    r = np.sqrt(x**2 + y**2)

    # Type-II electrons are excluded from the dot
    if r < R:
        return np.array([0.0, 0.0])

    if r == R:
        raise ValueError("The gradient is undefined at r = R.")

    dpsi_dr = first_derivative_type_II_2(x, y)

    # Calculate the shared factor with one division
    radial_factor = dpsi_dr / r

    dpsi_dx = radial_factor * x
    dpsi_dy = radial_factor * y

    return np.array([dpsi_dx, dpsi_dy])


# ------------------------------------------
# 2. LAPLACIAN

def laplacian_type_II_2(x, y):

    r = np.sqrt(x**2 + y**2)

    if r < R:
        return 0.0

    if r == R:
        raise ValueError("The Laplacian is undefined at r = R.")

    dpsi_dr = first_derivative_type_II_2(x, y)
    d2psi_dr2 = second_derivative_type_II_2(x, y)

    return d2psi_dr2 + dpsi_dr / r

# ------------------------------------------
# INPUTS and OUTPUTS
# ------------------------------------------

print("Enter the system parameters:")

# Type-I or Type-II system
system_type = input("Enter the system type ('type_I' or 'type_II'): ").strip().lower()

# Species: electron or hole
species = input("Enter the species ('electron' or 'hole'): ").strip().lower()

# Spin: up or down
spin = input("Enter the spin ('up' or 'down'): ").strip().lower()

# Coordinates
x = float(input("Enter the x coordinate: "))
y = float(input("Enter the y coordinate: "))

# Ensure valid inputs for system type, species, and spin
if system_type not in ("type_i", "type_ii"):
    raise ValueError("Choose 'type_I' or 'type_II'.")

if species not in ("electron", "hole"):
    raise ValueError("Choose 'electron' or 'hole'.")

if spin not in ("up", "down"):
    raise ValueError("Choose 'up' or 'down'.")

# Type-I particles and Type-II holes use a confined orbital.
# Type-II electrons use an outside-only orbital.
type_II_electron = (system_type == "type_ii" and species == "electron")

if type_II_electron:

    form = input(
        "Choose the Type-II form ('polynomial' or 'pade'): "
    ).strip().lower()

    if form not in ("polynomial", "pade"):
        raise ValueError("Choose 'polynomial' or 'pade'.")

output = input(
    "Choose 'wavefunction', 'gradient', or 'laplacian': "
).strip().lower()

if output not in ("wavefunction", "gradient", "laplacian"):
    raise ValueError("Choose 'wavefunction', 'gradient', or 'laplacian'.")

if type_II_electron:

    if form == "polynomial":

        if output == "wavefunction":
            result = type_II_wavefunction1(x, y)

        elif output == "gradient":
            result = gradient_type_II_1(x, y)

        else:
            result = laplacian_type_II_1(x, y)

    else:

        if output == "wavefunction":
            result = type_II_wavefunction2(x, y)

        elif output == "gradient":
            result = gradient_type_II_2(x, y)

        else:
            result = laplacian_type_II_2(x, y)

else:

    if output == "wavefunction":
        result = type_I_wavefunction(x, y)

    elif output == "gradient":
        result = gradient_type_I(x, y)

    else:
        result = laplacian_type_I(x, y)

print(f"{output} =", result)


# ------------------------------------------
# FINITE DIFFERENCE TESTS
# ------------------------------------------

# Questions if user wants to test the derivatives using finite differences
run_test = input(
    "Test the derivatives using finite differences? ('yes' or 'no'): ").strip().lower()

if run_test == "yes":

    # Choose the orbital and its analytical derivatives
    test_form = input("Choose 'type_i', 'polynomial', or 'pade' [note to test a type II hole, select type_i]: ").strip().lower()

    if test_form == "type_i":
        wavefunction = type_I_wavefunction
        gradient = gradient_type_I
        laplacian = laplacian_type_I

    elif test_form == "polynomial":
        wavefunction = type_II_wavefunction1
        gradient = gradient_type_II_1
        laplacian = laplacian_type_II_1

    elif test_form == "pade":
        wavefunction = type_II_wavefunction2
        gradient = gradient_type_II_2
        laplacian = laplacian_type_II_2

    else:
        raise ValueError("Choose 'type_i', 'polynomial', or 'pade'.")

    # Position and finite difference step size
    x_test = float(input("Enter the x coordinate to test: "))
    y_test = float(input("Enter the y coordinate to test: "))
    h = float(input("Enter the step size h, e.g. 0.0001: "))

    # Check that h is finite and positive, and that the coordinates are finite
    if not np.isfinite(h) or h <= 0:
        raise ValueError("h must be finite and positive.")

    # Shared factors for the finite-difference calculations
    inv_h = 1.0 / h
    half_inv_h = 0.5 * inv_h
    inv_h2 = inv_h * inv_h

    # Check that the coordinates are finite
    if not np.isfinite(x_test) or not np.isfinite(y_test):
        raise ValueError("The coordinates must be finite.")

    # Check the test does not cross the surface of the dot, which would make the derivatives undefined

    # Distance from the dot centre
    r_test = np.sqrt(x_test**2 + y_test**2)

    # Radii of the four displaced positions
    shifted_radii = np.array([
        np.sqrt((x_test + h)**2 + y_test**2),
        np.sqrt((x_test - h)**2 + y_test**2),
        np.sqrt(x_test**2 + (y_test + h)**2),
        np.sqrt(x_test**2 + (y_test - h)**2)
    ])

    # Check if the test position is exactly on the surface of the dot
    if r_test == R:
        raise ValueError("Derivatives are undefined at r = R.")

    # Check if the test position is inside or outside the dot
    # Ensure that the shifted positions do not cross the surface
    if r_test < R:
        if np.any(shifted_radii >= R):
            raise ValueError("The test reaches or crosses the dot surface. Use a smaller h.")

    # Check if the test position is outside the dot
    else:
        if np.any(shifted_radii <= R):
            raise ValueError("The test reaches or crosses the dot surface. Use a smaller h.")

    if ((test_form == "type_i" and r_test > R) or (test_form != "type_i" and r_test < R)):
        print("Note: this position is in the excluded region, so the orbital and its derivatives are all zero.")

    # ------------------------------------------
    # WAVEFUNCTION VALUES AT NEARBY POSITIONS

    psi_centre = wavefunction(x_test, y_test)

    psi_x_plus = wavefunction(x_test + h, y_test)
    psi_x_minus = wavefunction(x_test - h, y_test)

    psi_y_plus = wavefunction(x_test, y_test + h)
    psi_y_minus = wavefunction(x_test, y_test - h)

    # ------------------------------------------
    # NUMERICAL GRADIENT

    dpsi_dx_numerical = (psi_x_plus - psi_x_minus) * half_inv_h
    dpsi_dy_numerical = (psi_y_plus - psi_y_minus) * half_inv_h

    gradient_numerical = np.array([
        dpsi_dx_numerical,
        dpsi_dy_numerical
    ])

    # ------------------------------------------
    # NUMERICAL LAPLACIAN

    d2psi_dx2_numerical = (psi_x_plus - 2 * psi_centre + psi_x_minus) * inv_h2

    d2psi_dy2_numerical = (psi_y_plus - 2 * psi_centre + psi_y_minus) * inv_h2

    laplacian_numerical = d2psi_dx2_numerical + d2psi_dy2_numerical

    # ------------------------------------------
    # ANALYTICAL VALUES FROM YOUR FUNCTIONS

    gradient_analytical = gradient(x_test, y_test)
    laplacian_analytical = laplacian(x_test, y_test)

    # ------------------------------------------
    # COMPARE RESULTS

    gradient_error = np.abs(gradient_numerical - gradient_analytical)
    laplacian_error = abs(laplacian_numerical - laplacian_analytical)

    print("\nPosition =", (x_test, y_test))
    print("Step size h =", h)

    print("\nGRADIENT: [dpsi/dx, dpsi/dy]")
    print("Analytical     =", gradient_analytical)
    print("Finite diff.   =", gradient_numerical)
    print("Absolute error =", gradient_error)

    print("\nLAPLACIAN")
    print("Analytical     =", laplacian_analytical)
    print("Finite diff.   =", laplacian_numerical)
    print("Absolute error =", laplacian_error)


