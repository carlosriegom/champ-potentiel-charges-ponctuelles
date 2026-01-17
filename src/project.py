# Projet.py
# Champ et potentiel associés à des systèmes de charges ponctuelles
# Authors: Elena Prat et Jose Carlos Riego

import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

#-----------------------INITIALISATION DE VARIABLES---------------------------#

# Variables
q1,q2 = 1,-1                             # Charges q1 et q2 en e
d=0.1                                    # Distance entre les charges (m)
e = 1.602e-19#*(10**-19)                 # Charge d'un electron (C)
q1,q2 = e*q1, e*q2                       # Charge q1 et q2 (C)
d1,d2 =-d/2, d/2                         # Coordonnées x de q1 (x1) et q2 (x2). 
                                         # Les coordonnées y1,y2 = 0                  
k = 8.988e-9#*(10**9)                    # Constante de Coulomb (N·m²/C²)
charge=[q1,q2]                           # Vecteur avec les charges q1 et q2
dist=[d1,d2]                             # Vecteur avec les distances d1 et d2
n = 100                                  # Nombre de points où on evalue V et E

# Maillage de points (x,y) 
xmin=ymin=-0.1
xmax=ymax=0.1
x=np.linspace(xmin,xmax,n)
y=np.linspace(ymin,ymax,n)
xx,yy=np.meshgrid(x,y)

r1 = np.sqrt((xx - d1)**2 + (yy)**2)     # Vecteur ((x,y) - (x1,y1)) 
r2 = np.sqrt((xx - d2)**2 + (yy)**2)     # Vecteur ((x,y) - (x2,y2)) 
rayon=xmax/4                             # Region où onous n'évaluons pas E
dans1 = (r1 < rayon)
dans2 = (r2 < rayon)

#----------------------CALCUL DU CHAMP ELECTRIQUE E(x,y)---------------------#
Ex, Ey = [0]*n, [0]*n
print(np.shape(Ex)) 

def E(q, d, x, y):
    r = ((x-d)**2+y**2)**(3/2)
    return k*q*(x-d)/r, k*q*y/r

for c in range(2):
    ex, ey = E(charge[c],dist[c], xx, yy)
    Ex = Ex + ex
    Ey = Ey + ey
    
  
# Défine la region où nous n'évaluons pas E   
Ex[r1<rayon] = 0
Ex[r2<rayon] = 0
Ey[r1<rayon] = 0
Ey[r2<rayon] = 0                                

#-------------------------CALCUL DU POTENTIEL V(x,y)--------------------------#
def pot(xm,ym):
	return k*(q1/np.sqrt((xm-d1)**2+ym**2) + q2/np.sqrt((xm-d2)**2+ym**2))
V = pot(xx,yy)

#--------------------------AUTRES CALCULS (1 CHARGE)--------------------------#
gamma = 10          # Facteur qu'on fait varier E et V
xp = yp = 0.1       # Point avec lequel con va comparer E et V
qp = gamma*q1       # Nouvelle valeur de la charge
# Nouvelle point
xpp = gamma*xp
ypp = gamma*xp


# Calcul de E et V
E1x, E1y = E(q1,d1, xp, yp) 
E2x, E2y = E(q1,d1, xpp, ypp) 
E3x, E3y = E(qp,d1, xp, yp) 
E1 = np.sqrt(E1x**2 + E1y**2)
E2 = np.sqrt(E2x**2 + E2y**2)
E3 = np.sqrt(E3x**2 + E3y**2)
V1 = k*(q1/np.sqrt((xp-d1)**2+yp**2))
V2 = k*(q1/np.sqrt((xpp-d1)**2+ypp**2))
V3 = k*(qp/np.sqrt((xp-d1)**2+yp**2))

# Coefficients alfa = E2/E1 et beta = V2/V1
alfa_t2 = gamma**(-2)
alfa_t3 = gamma
alfa2 = E2/E1
alfa3 = E3/E1
relacion_alfa_2 = (alfa2 - alfa_t2 )/alfa_t2
relacion_alfa_3 = (alfa3 - alfa_t3 )/alfa_t3
beta_t2 = gamma**(-1)
beta_t3 = gamma
beta2 = V2/V1
beta3 = V3/V1
relacion_beta_2 = (beta2 - beta_t2 )/beta_t2
relacion_beta_3 = (beta3 - beta_t3 )/beta_t3


# On obtient ces valeurs
"""
print('q cte')
print(E2, V2, alfa_t2, relacion_alfa_2, beta_t2, relacion_beta_2)
print('r cte')
print(E3, V3, alfa_t3, relacion_alfa_3, beta_t3, relacion_beta_3)
"""
#------------------------------RÉPRÉSENTATIONS--------------------------------#
# Champ electrostatique
plt.subplot(1,2,1)
plt.quiver(xx,yy,Ex,Ey,headwidth=4)
ax = plt.gca()
ax.set_title('Champ Electrostatique')
ax.set_xlabel('$X(m)$')
ax.set_ylabel('$Y(m)$')
plt.gca().set_aspect('auto', adjustable='box')
for i in range(2):
   if(charge[i] > 0): r = 'r'
   else: r = 'b'
   ax.add_artist(plt.Circle((dist[i], -0), xmax/(20), color=r))

# Potentiel
plt.subplot(1,2,2)
xmax_plot = ymax_plot = xmax
xmin_plot = ymin_plot = xmin
Vmin = -1.2811542089059666e-25
Vmax = 1.2811542089059677e-25
C = plt.contourf(xx, yy, V, n, cmap='viridis')
Cb = plt.colorbar(C)
ax = plt.gca()
Cb.ax.set_ylabel('V', rotation=0)
C.set_clim(Vmin,Vmax)
ax.set_xlabel('$X(m)$')
ax.set_ylabel('$Y(m)$')
ax.set_title('Potentiel')
plt.gca().set_aspect('auto', adjustable='box')
ax.set_xlim([xmin_plot, xmax_plot])
ax.set_ylim([ymin_plot, ymax_plot])
for i in range(2):
   if(charge[i] > 0): r = 'r'
   else: r = 'b'
   ax.add_artist(plt.Circle((dist[i], 0), xmax_plot/(20), color=r))

# Potentiel en 3D
fig = plt.figure()
ax1 = fig.add_axes(Axes3D(fig))
ax1.plot_surface(xx, yy, V, rstride=1, cstride=1, cmap='viridis')
ax1.set_xlabel('$X(m)$')
ax1.set_ylabel('$Y(m)$')
ax1.set_zlabel('$V$', rotation= 0)
ax1.set_title('Representation 3D du potentiel')
plt.gca().set_aspect('auto', adjustable='box')
#ax1.set_zlim([-10, 10])

plt.show()