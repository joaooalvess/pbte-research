import numpy as np
from geometria_fio import calcular_estados_transversais, h_bar

resultados = calcular_estados_transversais()

e_charge = 1.602176634e-19
E_g = 190e-3*e_charge

# o espaço de vetores de onda é contínuo, então podemos discretizá-lo para a análise
Nk = 400

kx_max = 0.10  # Å^-1

# Vetor de onda em Å^-1
kx_angstrom_inv = np.linspace(0, kx_max, Nk)

# Conversão para m^-1 (unidades SI)
kx = kx_angstrom_inv * 1e10

# vamos implementar a energia lambda auxiliar, que soma, sem a correção parabólica, 
# a energia transversal com a energia cinética longitudinal

for nome, massas in resultados.items():
    m_x = massas["mx"]

    # energia cinética longitudinal
    E_cin_longitudinal = (h_bar**2 * kx**2) / (2 * m_x)

    # energia lambda auxiliar
    E_lambda = np.zeros((len(massas["energias_perp"]), Nk))

    for n, E_perp in enumerate(massas["energias_perp"]):
        E_lambda[n, :] = E_perp + E_cin_longitudinal

    resultados[nome]["E_lambda"] = E_lambda

E_lambda_transversal = resultados["transversal"]["E_lambda"]

E_lambda_longitudinal = resultados["longitudinal"]["E_lambda"]

for nome, dados in resultados.items():

    E_lambda = dados["E_lambda"]

    print(f"\nVale: {nome}")
    print("Dimensões:", E_lambda.shape)

    # print("Energia inicial:",
          # E_lambda[0, 0] / e_charge * 1e3, "meV")

    # print("Energia final:",
          # E_lambda[0, -1] / e_charge * 1e3, "meV")

# agora vamos implementar o método de newton para realizar o calculo da não parabolicidade
# da energia, que retornará a energia física E(kx) a partir da energia lambda E_lambda(kx)

def energia_newton(E_g, e_ref):

    # Estimativa inicial
    E_old = e_ref

    tol_rel = 1e-10
    tol_abs = 1e-30  # J
    max_iter = 50

    for i in range(max_iter):

        # função F(E)
        F = E_old - (E_g * e_ref) / (E_old + E_g)

        # derivada F'(E)
        dF = 1 + (E_g * e_ref) / (E_old + E_g)**2

        # atualização de Newton
        E_new = E_old - F/dF

        # verificação da convergência
        erro = abs(E_new - E_old)

        if erro <= tol_abs + tol_rel * abs(E_new):
            return E_new

        # Atualiza a estimativa para a próxima iteração
        E_old = E_new

    raise RuntimeError("Método de Newton não convergiu.")

e_ref_teste = resultados["transversal"]["E_lambda"][0, 0]

E_teste = energia_newton(E_g, e_ref_teste)

print("\nLambda:", e_ref_teste/e_charge*1e3,"meV")
print("Energia em meV:", E_teste/e_charge*1e3,"meV")