import numpy as np

# constantes
h_bar = 1.054571817e-34
m_e = 9.1093837e-31
L = 10e-9
#dx = L/(N+1)
#alfa = h_bar**2/(2*m_e*(dx**2))
n = [5,10,20,40,80]
resultados = []

# valor analitico
E_1 = ((h_bar*np.pi)**2)/(2*m_e*(L**2))

for N in n:

    dx = L/(N+1)
    alfa = h_bar**2/(2*m_e*(dx**2))

    # criacao da matriz hamiltoniana discreta
    diag0 = np.full(N, 2*alfa)
    diag1 = np.full(N-1,-1*alfa)

    h0 = np.diag(diag0)
    h1 = np.diag(diag1,k=1)
    h2 = np.diag(diag1,k=-1)

    h = h0 + h1 + h2

    # autovalores de H(psi) = E(psi)
    autoenergias, autoestados = np.linalg.eigh(h)

    erro = abs((autoenergias[0]-E_1)/E_1*100)

    resultados.append([N,erro])

print(resultados)

"""
# hamiltoniana
print(h)
print(autoenergias)
print(autoestados)

# print(E_1)
# print(f"A diferença entre a solucao analitica e o calculo da primeira autoenergia eh:{abs(autoenergias[0]-E_1):.25f}")
# print(f"O erro eh:{abs((autoenergias[0]-E_1)/E_1)*100:.2f}")
"""
