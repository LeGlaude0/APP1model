# 

# Simulation: oscillation de la grue 
# Equipe 11.62 2023 

import math 
import matplotlib.pyplot as plt 
import numpy as np 
import tkinter as tk 


### Constantes 
g = 9.81         # gravitation [m/s**2] 
rho = 997       # masse volumique de l'eau [kg/m**3] 

### Paramètres  
m_plateforme = 1.5          # masse de la plateforme et du bras articulé de la grue[kg] 
mcharge = 0.3     # masse du bloc déplacé [kg] 
L = 0.6           # longueur de la plateforme [m] 
h = 0.08         # hauteur de la plateforme [m] 
D = 2            # coefficient d'amortissement de l'oscillation 
d = 0.7           # ?? distance (horizontale) entre la charge et L/2 (la position initiale du centre de gravité de la) 
hcharge = 0.771    # hauteur finale de la charge (après déplacement) 
m_speed = 0.01    # vitesse de déplacement de la charge [m/s] 
m_tot = m_plateforme + mcharge   # masse totale [kg] 


### Calculs utiles 
Him = (m_tot)/(rho*(L**2))        # l'enfoncement de la barge dans l'eau 
Vim = Him*(L**2)                  # volume de la partie immergée de la plateforme 
F = Vim*rho*g                     # force d'Archimède 

theta_max1 = math.atan((h-Him)/(L/2))*(180/np.pi)   # SUBMERSION inclinaison maximale de la barge avant la submersion 
theta_max2 = math.atan((Him)/(L/2))*(180/np.pi)     # SOULEVEMENT inclinaison maximale de la barge avant la submersion 

def position_centre_poussée_en_fonction_t(l, h1, h2):
    """position du centre de poussée en fonction de h1, h2 exprimés en fonction de theta""" 
    lc = (l * (h1 + 2*h2)) / (3 * (h1 + h2))
    Yc = (-1) * (l/2) + lc

    return Yc

### Paramètres de la simulation 

step = 0.01       # pas (dt) [s] 
end = float(input("\nCombien de temps voulez-vous que la simulation dure (en s): "))      # durée [s]  

t = np.arange(0, end, step) 
omega = np.empty_like(t)           # vitesse angulaire 
theta = np.empty_like(t)           # theta 
a = np.empty_like(t) 
E_charge = np.empty_like(t) 
E_K = np.empty_like(t) 
E_poussée = np.empty_like(t) 
E_flotteur = np.empty_like(t) 
E_tot = np.empty_like(t) 

def simulation(): 
    """ 
    pre: - 
    post: exécute une simulation jusqu'à t=end par pas de dt=step. 
          Remplit les listes theta, v, a; des angles, vitesses et accélérations. 

    """ 

    # conditions initiales 
    omega[0] = 0 
    theta[0] = 0
    a[0] = 0
    E_charge[0] = 0 
    E_poussée[0] = 0 
    E_K[0] = 0 
    E_flotteur[0] = 0 
    E_tot[0] = 0

    movement = input("Masse qui bouge (tapez True ou False): ")

    if movement != "True":
        print("\nLe mouvement de la charge n'étant pas activé, nous allons donner à notre système un theta de départ différent de 0 pour observer les oscillations.")
        theta[0] = float(input("Entrez la valeur initale de theta (en °): ")) * (np.pi/180)
    log = input("\nLogs de la simulation (tapez True ou False): ") 

    for i in range(len(t)-1): 

        dt = step 

        if movement == "True":
            new_d = min(step*i*m_speed, d) * np.cos(theta[i]) - hcharge * np.sin(theta[i])
        else:
            new_d = 0

        h1 = Him + (L * np.tan(theta[i])) / 2  # longueur de la grande base du "trapèze" immergé lorsque la barge est inclinée  
        h2 = Him - (L * np.tan(theta[i])) / 2  # longueur de la petite base du "trapèze" immergé lorsque la barge est inclinée 

        # calcul accélération, vitesse, position 
        
        I = (1/12) * m_tot * (L**2 + h**2) + mcharge * new_d**2
        
        cd = (-1) * (mcharge * g) * (new_d)  
        yc =  position_centre_poussée_en_fonction_t(L, h1, h2)
        yg = (mcharge * new_d) / (m_tot)
        cr = (yc - yg) * F 

        if log == "True":
            print("######### t = {} #########".format(i*dt))
            print("h1 : {0:>20} h2 : {1:>20} Him : {2:>19}".format(h1, h2, Him))
            print("yg : {0:>20} yc : {1:>20}".format(yg, yc))
            print("cd : {0:>20} cr : {1:>20}".format(cd, cr))

        a[i+1] = ((cr+cd) / m_tot) / I 

        omega[i+1] = omega[i] + (a[i] - D*omega[i] / I) * dt
        theta[i+1] = theta[i] + omega[i] * dt
        
        ######### Energie #########   

        E_charge[i+1] = m_tot * g * (yg) 
        E_poussée[i+1] = -m_tot * g * (yc - position_centre_poussée_en_fonction_t(L, Him, Him)) 
        E_K[i+1] = I * omega[i] * omega[i]/2 #Energie cinétique de rotation
        E_flotteur[i+1] = (-1) * cr * theta[i] 
        E_tot[i+1] = E_charge[i+1] + E_flotteur[i+1] + E_K[i+1] + E_poussée[i+1] 

def graphiques(): 

    plt.figure(1) 
    plt.plot(t,a, label="a", ) 
    plt.legend() 
    plt.title("Graphique accélération du système") 
    plt.show() 
    
    plt.figure(2) 
    plt.plot(t,omega, label="omega") 
    plt.legend() 
    plt.title("Grapique évolution de la vitesse angulaire") 
    plt.show() 

    plt.figure(3) 
    plt.axhline(y = theta_max1, color = 'r', linestyle = '--', label= "soulevement")  
    plt.axhline(y = theta_max2, color = 'b', linestyle = '--', label= "submersion")  
    plt.plot(t,theta*(180/np.pi), label="theta") 
    plt.legend() 
    plt.title("Graphique évolution de l'angle") 
    plt.show() 

    plt.figure(4) 
    plt.plot(t, E_charge, color = 'r',label="charge") 
    plt.plot(t, E_K, color = 'b', label="cinétique") 
    plt.plot(t, E_tot, color = 'g', label="total") 
    plt.plot(t, E_flotteur, color = 'm', label="flotteur") 
    plt.plot(t, E_poussée, color = 'y', label="poussée") 
    plt.legend() 
    plt.title("Graphique évolution des energies") 
    plt.show()

    plt.figure(5)
    plt.title("Diagramme de phase")
    plt.plot(theta*(180/np.pi), omega*(np.pi/180))
    plt.xlabel("theta (º)")
    plt.ylabel("omega (º/s)")
    plt.title("Diagramme de phase") 
    plt.show()

### programme principal 

simulation()
graphiques() 

 
 
 
 
 
 

 