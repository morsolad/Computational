import numpy as np
import matplotlib.pyplot as plt

#only for the diffusino equation as these equatino use central differnce plugged into it
def ParabolicDiffusionFixedBC(spaceArray,timeStep=1e-10,spaceStep=1e-10, endTime=10,D=10 ):


    nextTimeStep=np.zeros(len(spaceArray))
    for i in range(0,int(endTime/timeStep)):

        #setting up vectorised gradient caluations
        leftPoint = spaceArray[2:]
        rightPoint = spaceArray[:-2]

        #calculating the next time step
        nextTimeStep[1:-1] = spaceArray[1:-1]+D*(timeStep/spaceStep**2)*(leftPoint-2*spaceArray[1:-1]+rightPoint)

        #fixing BC
        nextTimeStep[0] = spaceArray[0]
        nextTimeStep[-1] = spaceArray[-1]

        spaceArray = nextTimeStep
    return spaceArray


def HyperbolicWave():
    





# 1. Spatial parameters
D = 1.0
dx = 1 / 40.0         # h = 1/40
nx = int(1 / dx) + 1  # 41 points to cover 0 to 1
x = np.linspace(0, 1, nx)

# 2. Time parameters derived from d = 0.25
# The parameter d represents the mesh Fourier number: d = D * dt / dx^2
# Therefore, dt = d * dx^2 / D
d = 0.25
dt = d * (dx**2) / D  # Calculates to 0.00015625

endTime = 0.005       # Extracting the t-value for the (Left) plot

# 3. Initial triangular distribution (matching previous visual)
u_initial = np.maximum(0, 1 - 10 * np.abs(x - 0.25))

# 4. Run simulation
u_final = ParabolicDiffusionFixedBC(u_initial, dt, dx, endTime, D)
# 5. Plotting
plt.figure(figsize=(6, 5))

plt.plot(x, u_initial, color='black', linestyle='--', marker='.', label='Initial (t=0)')
plt.plot(x, u_final, color='blue', linestyle='-', marker='.', label=f'Diffused (t={endTime})')

plt.title(f"Explicit Diffusion (D={D}, h=1/40, d={d})", fontsize=11)
plt.xlabel('x', fontsize=12)
plt.ylabel('u(x)', fontsize=12)
plt.xlim(0, 1)
plt.ylim(0, 1.05)
plt.grid(True, linestyle=':')
plt.legend()

plt.tight_layout()
plt.show()


