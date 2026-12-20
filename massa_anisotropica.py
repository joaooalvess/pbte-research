import numpy as np

# constantes
h_bar = 1.054571817e-34
m_e = 9.1093837e-31
Lx = 15e-9
Ly = 10e-9
resultados = []

Nx = 50
Ny = 50
N = Nx*Ny

dx = Lx/(Nx+1)
dy = Ly/(Ny+1)

massas_analisadas = [(1*m_e,0.2*m_e),(0.2*m_e,1*m_e)]

for m_x,m_y in (massas_analisadas):

    alfa_x = (h_bar)**2/((2*m_x)*(dx)**2)
    alfa_y = (h_bar)**2/((2*m_y)*(dy)**2)

    H = np.zeros((N,N))

    # preenche a hamiltoniana 

    for i in range(Ny):
        for j in range(Nx):
            p = i*Nx + j
            H[p,p] = 2*alfa_x + 2*alfa_y # diagonal 

            # conexões verticais
            if i > 0:
                H[p, p-Nx] = -1*alfa_y
            if i < Ny-1:
                H[p, p+Nx] = -1*alfa_y

            # conexões horizontais
            if j > 0:
                H[p, p-1] = -1*alfa_x
            if j < Nx-1:
                H[p, p+1] = -1*alfa_x

    print(H)

    # verificacao se a matriz é simétrica
    print(np.allclose(H, H.T))

    # autovalores (autoenergias)
    autoenergias, autoestados = np.linalg.eigh(H)

    print(f"\nMassas: mx={m_x/m_e} me, my={m_y/m_e} me")

    for n in range(5):
        print(f"Estado {n}: {autoenergias[n]:.6e} J")

    # print(autoenergias)

    # autoenergias = autoenergias.reshape(Nx,Ny)
   


    import matplotlib.pyplot as plt

    num_estados = 1

    for n in range(num_estados):

        psi = autoestados[:, n].reshape(Ny, Nx)

        plt.figure()

        plt.imshow(np.abs(psi)**2, origin='lower',
                extent=[0, Lx, 0, Ly],
                cmap='viridis')

        plt.colorbar(label='Densidade de probabilidade')
        plt.xlabel('x (m)')
        plt.ylabel('y (m)')
        plt.title(f'Estado {n}')

        plt.savefig(f"estado_{n}_{m_x/m_e},{m_y/m_e}.png", dpi=300,
                    bbox_inches="tight")

        plt.close()

