import numpy as np

# fundamental constants
hbar = 1.054* 10**(-34)
c = 299792458
epsilon_0 = 8.854187817e-12

#atom constants
Natom = 8e5
T = 1.11
Tlife = 1
Tp = 0.01 #普通Ramsey 0.1

#optical lattice
wavelength = 532* 10**(-9)
k_L = 2*np.pi/(2*wavelength)
K = 2*np.pi/wavelength
k = np.sqrt(2)*K

# dtheta = (Natom)**(-1/2) ##SQL
# dtheta = (Natom)**(-5/6) ##OAT
dtheta = 1.917*Natom**(-0.9976) ##HL
eta = 0.6 # 0<eta<1

waist = 50e-6

#ligo
F_ligo = 450
L = 4000
Leff_ligo = 2*F_ligo/np.pi*L
fp_ligo = c/(4*F_ligo*L)
Mass_mirror = 40
f0 = 0 #no resonance frequency

#atom constants 2
atom_units = 2*np.pi*hbar*(2.48832e-8)
U0_ER = 0.1
V0_ER = 6

#87Rb
Mass_Rb = 86.909184*1.6605402*(10**(-27))
ER_Rb = (hbar*K)**2 /(2*Mass_Rb)
U0_Rb = U0_ER*ER_Rb
# alpha_1064_Rb = 710.990*atom_units
omega_0_Rb = 2*np.pi*377.1*1e12
alpha_0_Rb = 0.0794*hbar*2*np.pi*1e-4
omega_1064 = 2*np.pi/(1064e-9)*c
omega_532 = 2*np.pi/(532e-9)*c
alpha_1064_Rb = np.abs(omega_0_Rb**2/(omega_0_Rb**2-omega_1064**2))*alpha_0_Rb
alpha_532_Rb = np.abs(omega_0_Rb**2/(omega_0_Rb**2-omega_532**2))*alpha_0_Rb

I0_Rb = 2*U0_Rb*epsilon_0*c/alpha_1064_Rb
P_U_Rb = 0.5*np.pi*(waist**2)*I0_Rb
Parm_Rb = P_U_Rb
# Parm_Rb = 2*P_U_Rb

V0_Rb = V0_ER*ER_Rb
I0_532_Rb = 2*V0_Rb*epsilon_0*c/alpha_532_Rb
# Parm_532_Rb = 2*0.5*np.pi*(waist**2)*I0_532_Rb
Parm_532_Rb = 0.5*np.pi*(waist**2)*I0_532_Rb

#7Li
Mass_Li = 7.01600*1.6605402*(10**(-27))
ER_Li = (hbar*K)**2 /(2*Mass_Li)
U0_Li = U0_ER*ER_Li
alpha_1064_Li = 260.664*atom_units

I0_Li = 2*U0_Li*epsilon_0*c/alpha_1064_Li
P_U_Li = 0.5*np.pi*(waist**2)*I0_Li
Parm_Li = P_U_Li
# Parm_Li = 2*P_U_Li

V0_Li = V0_ER*ER_Li
alpha_532_Li = 284.36*atom_units
I0_532_Li = 2*V0_Li*epsilon_0*c/alpha_532_Li
# Parm_532_Li = 2*0.5*np.pi*(waist**2)*I0_532_Li
Parm_532_Li = 0.5*np.pi*(waist**2)*I0_532_Li

#133Cs
Mass_Cs = 132.905451932*1.6605402*(10**(-27))
ER_Cs = (hbar*K)**2 /(2*Mass_Cs)
U0_Cs = U0_ER*ER_Cs
alpha_1064_Cs = 1199.525*atom_units

I0_Cs = 2*U0_Cs*epsilon_0*c/alpha_1064_Cs
P_U_Cs = 0.5*np.pi*(waist**2)*I0_Cs
# Parm_Cs = 2*P_U_Cs
Parm_Cs = P_U_Cs

omega_0_Cs = 2*np.pi*335.1*1e12
alpha_0_Cs = 0.1001*hbar*2*np.pi*1e-4
omega_1064 = 2*np.pi/(1064e-9)*c
omega_532 = 2*np.pi/(532e-9)*c
alpha_1064_Cs = np.abs(omega_0_Cs**2/(omega_0_Cs**2-omega_1064**2))*alpha_0_Cs
alpha_532_Cs = np.abs(omega_0_Cs**2/(omega_0_Cs**2-omega_532**2))*alpha_0_Cs

V0_Cs = V0_ER*ER_Cs
I0_532_Cs = 2*V0_Cs*epsilon_0*c/alpha_532_Cs
# Parm_532_Cs = 2*0.5*np.pi*(waist**2)*I0_532_Cs
Parm_532_Cs = 0.5*np.pi*(waist**2)*I0_532_Cs