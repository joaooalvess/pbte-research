import numpy as np

# Constantes físicas
h_bar = 1.054571817e-34
m_e = 9.1093837e-31

# Geometria transversal
Ly = 12e-9
Lz = 12e-9

# Discretização
Ny = 50
Nz = 50

N = Ny * Nz

dy = Ly/(Ny+1)
dz = Lz/(Nz+1)

resultados = {}

# Massas efetivas dos vales
vales = {
    "transversal": {
        "mx": 0.024 * m_e,
        "my": 0.168 * m_e,
        "mz": 0.034 * m_e,
        "nv": 2
    },

    "longitudinal": {
        "mx": 0.168 * m_e,
        "my": 0.024 * m_e,
        "mz": 0.034 * m_e,
        "nv": 2
    }
}

for nome, massas in vales.items():

    m_x = massas["mx"]
    m_y = massas["my"]
    m_z = massas["mz"]

    alfa_y = (h_bar)**2/((2*m_y)*(dy)**2)
    alfa_z = (h_bar)**2/((2*m_z)*(dz)**2)

    H = np.zeros((N,N))

    # preenche a hamiltoniana 

    for i in range(Nz):
        for j in range(Ny):
            p = i*Ny + j
            H[p,p] = 2*alfa_y + 2*alfa_z # diagonal 

            # conexões verticais
            if i > 0:
                H[p, p-Ny] = -1*alfa_z
            if i < Nz-1:
                H[p, p+Ny] = -1*alfa_z

            # conexões horizontais
            if j > 0:
                H[p, p-1] = -1*alfa_y
            if j < Nz-1:
                H[p, p+1] = -1*alfa_y

    # verificacao se a matriz é simétrica
    print(np.allclose(H, H.T))

    # autovalores (autoenergias)
    autoenergias, autoestados = np.linalg.eigh(H)

    resultados[nome] = {
    "energias_perp": autoenergias.copy(),
    "mx": m_x,
    "my": m_y,
    "mz": m_z,
    "nv": massas["nv"]
    }

    print(f"\nMassas: my={m_y/m_e} me, mz={m_z/m_e} me")

    for n in range(5):
        print(f"Estado {n}: {autoenergias[n]:.6e} J")

    # print(autoenergias)

    import matplotlib.pyplot as plt

    num_estados = 1

    for n in range(num_estados):

        psi = autoestados[:, n].reshape(Nz, Ny)

        plt.figure()

        plt.imshow(np.abs(psi)**2, origin='lower',
                extent=[0, Ly, 0, Lz],
                cmap='viridis')

        plt.colorbar(label='Densidade de probabilidade')
        plt.xlabel('x (m)')
        plt.ylabel('y (m)')
        plt.title(f'Estado {n}')

        plt.savefig(f"estado_{n}_{m_y/m_e},{m_z/m_e}.png", dpi=300,
                    bbox_inches="tight")

        plt.close()
