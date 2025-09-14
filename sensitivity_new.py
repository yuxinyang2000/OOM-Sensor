import numpy as np
from atom_parameters import *

def W_alpha(f,alpha):
        Tm = 1/(2*f)
        n = np.floor(Tlife/Tm)
        res = np.sin(alpha)
        for k in np.arange(1,n+1):
            tk = k*Tm
            res += 2*((-1)**(k))*np.sin(2*np.pi*f*tk+alpha)
        res += (-(-1)**n) * np.sin(2*np.pi*f*Tlife+alpha)
        return(np.abs(res/(2*np.pi*f*T)))

Nf = 2000
f_list = np.logspace(-3, 3, Nf)

def Wmax(f):
    alpha_list = np.arange(100)*np.pi/100
    W_list = [np.abs(W_alpha(f,alpha)) for alpha in alpha_list]
    return(np.max(W_list))

# One should generate Wmax_list.npy first
# Wmax_list = [Wmax(f) for f in f_list]
# np.save("../data/Wmax_list.npy",Wmax_list)
Wmax_list = np.load("../data/Wmax_list.npy")

def Wmax_fast(f):
    if f in f_list:
        f_id = list(f_list).index(f)
        return(Wmax_list[f_id])
    else:
        return(Wmax(f))
    
def T_phi(f,F):
    fp = c/(4*F*L)
    return(1/2*2*K*L*(2*F/np.pi)/np.sqrt(1+(f/fp)**2))
        
def T_theta(f,F,atom="Li"):
    fp = c/(4*F*L)
    U0 = 0
    if atom == "Li":
        U0 += U0_Li
    elif atom == "Rb":
        U0 += U0_Rb
    elif atom == "Cs":
        U0 += U0_Cs

    T_Phi = 1/2*2*K*L*(2*F/np.pi)/np.sqrt(1+(f/fp)**2)
    Ttheta = eta*(U0*T/hbar)*T_Phi
    # T_Phi = 1/2*2*K*L*(2*F/np.pi)/np.sqrt(1+(f/fp)**2)
    # Ttheta = 2*eta*(U0*Tlife/hbar)*T_Phi
    Ttheta *= Wmax_fast(f)
    return(Ttheta)
    
def Sroot_atom(f,F,atom="Li"):
    # Sroot_theta_proj = np.sqrt(2*Tlife)*dtheta
    Sroot_theta_proj = np.sqrt(T)*dtheta
    res = Sroot_theta_proj/T_theta(f,F,atom)
    return(res)

def Sroot_rad_U(f,F,atom="Li"):
    fp = c/(4*F*L)
    w = 2*np.pi*f

    Parm = 0
    if atom == "Li":
        Parm += Parm_Li
    elif atom == "Rb":
        Parm += Parm_Rb
    elif atom == "Cs":
        Parm += Parm_Cs
    elif atom == "LIGO":
        Parm += 5200

    FP_constant = 2*F/(np.pi*np.sqrt(1+(f/fp)**2))

    Sroot_n = 4/(Mass_mirror*L*w**2) 
    # Sroot_n *= np.sqrt(hbar*K*Parm/c)
    Sroot_n *= np.sqrt(hbar*K*2*Parm/c)
    Sroot_n *= FP_constant
    return(Sroot_n)

def Sroot_rad_V(f,atom="Li"):
    w = 2*np.pi*f

    Parm_532 = 0
    if atom == "Li":
        Parm_532 += Parm_532_Li
    elif atom == "Rb":
        Parm_532 += Parm_532_Rb
    elif atom == "Cs":
        Parm_532 += Parm_532_Cs

    Sroot_n = 4/(Mass_mirror*L*w**2) 
    Sroot_n *= np.sqrt(hbar*2*2*K*Parm_532/c)
    return(Sroot_n)

def Sroot_without_shot(f,F,atom="Li"):
    S_n = Sroot_atom(f,F,atom)**2 + Sroot_rad_U(f,F,atom)**2
    return(np.sqrt(S_n))

def Sroot_shot(f,atom="Li"):
    w = 2*np.pi*f
    Parm = 0
    if atom == "Li":
        Parm += Parm_Li
    elif atom == "Rb":
        Parm += Parm_Rb
    elif atom == "Cs":
        Parm += Parm_Cs
    res = w
    res *= np.sqrt(2*hbar/(Parm*c*K))
    return(res)

def Sroot_photon(f,F,atom="Li"):
    S_n = Sroot_rad_U(f,F,atom)**2 + Sroot_shot(f,atom)**2
    # S_n += Sroot_rad_V(f,atom)**2
    return(np.sqrt(S_n))


def Sroot_n(f,F,atom="Li"):
    S_n = Sroot_atom(f,F,atom)**2 + Sroot_rad_U(f,F,atom)**2 + Sroot_shot(f,atom)**2
    # S_n += Sroot_rad_V(f,atom)**2
    return(np.sqrt(S_n))

def Sroot_SQL(f,atom="Li",F0=1):
    return(np.sqrt(2*Sroot_atom(f,F0,atom)*Sroot_rad_U(f,F0,atom)))

def Sroot_SQL_Ligo(f):
    Sroot = np.sqrt(8*hbar/Mass_mirror)/(2*np.pi*f*L)
    return(Sroot)

def A(f,F,atom="Li"):
    return(Sroot_rad_U(f,F,atom)/Sroot_atom(f,F,atom))

def A_max(f,atom="Li"):
    w = 2*np.pi*f
    U0 = 0
    Parm = 0
    if atom == "Li":
        U0 += U0_Li
        Parm += Parm_Li
    elif atom == "Rb":
        U0 += U0_Rb
        Parm += Parm_Rb
    elif atom == "Cs":
        U0 += U0_Cs
        Parm += Parm_Cs

    # res = (16*np.sqrt(2)/np.pi**2)*eta*U0/(Mass_mirror*dtheta*w**2)*Wmax_fast(f)*np.sqrt((Parm*T*K**3/(hbar*c)))/(4*f*L/c)**2
    res = (4*c**2)*eta*U0/(Mass_mirror*dtheta*w**4*L**2)*Wmax_fast(f)*np.sqrt(Parm*2*T*K**3/(hbar*c))
    return(res)

def Sroot_LB_withoutV(f,atom="Li",F0=1):
    Kmax = A_max(f,atom)
    Sr_SQL = Sroot_SQL(f,atom,F0)
    if Kmax >= 1:
        return(Sr_SQL)
    else:
        return(Sr_SQL*np.sqrt((Kmax+1/Kmax)/2))
    

def Sroot_LB(f,atom="Li",F0=1):
    Kmax = A_max(f,atom)
    Sr_SQL = Sroot_SQL(f,atom,F0)
    if Kmax >= 1:
        S = Sr_SQL**2 
        # S += Sroot_rad_V(f,atom)**2
        S += Sroot_shot(f,atom)**2
        return(np.sqrt(S))
    else:
        S = (Sr_SQL**2)*(Kmax+1/Kmax)/2 
        # S += Sroot_rad_V(f,atom)**2
        S += Sroot_shot(f,atom)**2
        return(np.sqrt(S))
    
def Kappa_LIGO(f,F,atom="Li"):
    Srp = Sroot_rad_U(f,F,atom) ** 2
    Ssql = Sroot_SQL_Ligo(f) ** 2
    return(2*Srp/Ssql)

def S_LIGO(f,F,atom="Li"):
    kappa = Kappa_LIGO(f,F,atom)
    Ssql = Sroot_SQL_Ligo(f) ** 2
    res = Ssql * (kappa + 1/kappa) / 2
    return(res)

def Y(f,ftar):
    Tm = 1/(2*ftar)
    n = np.floor(Tlife/Tm)
    w = 2*np.pi*f
    res = -np.exp(1j*0)
    for k in np.arange(1,n+1):
        tk = k*Tm
        res += 2*((-1)**(k-1))*np.exp(-1j*w*tk)
    res += ((-1)**n) * np.exp(-1j*w*Tlife)
    # res *= 1j/(2*np.pi*f*T)
    res *= 1j/(2*np.pi*f*Tlife)
    return(res)

Nf = 2000
f_list = np.logspace(-3, 3, Nf)