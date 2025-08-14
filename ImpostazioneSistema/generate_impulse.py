import numpy as np

def LREC(t, T=1, L=1): # VERIFICATO FUNZIONANTE
    out = np.zeros(np.shape(t))
    out[np.array(t<(T*L)) & np.array(t>0)] = 1/(2*T*L)
    out[t==0] = 1/(4*T*L)
    out[t==(T*L)] = 1/(4*T*L)
    return out

def LRC(t,T=1, L=1): # VERIFICATO FUNZIONANTE
    out = np.zeros(np.shape(t))
    mask = np.array(t<=(T*L)) & np.array(t>=0)
    shape = 1/(2*T*L)*(1-np.cos((2*np.pi*t)/(L*T)))
    out[mask] = shape[mask]
    return out

# def Qfunction(t):
#     T_sample = t[1]-t[0]
#     Q = np.zeros(len(t))
#     for t_current in len(t):
#         tau = np.arange(-6,t_current)*T_sample
#         Q[t_current] = - 1/np.sqrt(2*np.pi) * np.sum(np.exp(-tau**2/2))*T_sample
#     return Q

# def GMSK(t, Bb)

# def LSRC(t,T=1, L=1):
#     out = np.zeros(np.shape(t))
#     out[np.array(t<=(T*L)) & np.array(t>=0)] = 1/(2*T*L)*(1-np.cos((2*np.pi*t)/(L*T)))
#     return out

def qimpulse(t, T_symbol, g=LREC, L=1): # VERIFICATO FUNZIONANTE
    T_sample = t[1]-t[0]
    t_complete = None
    if not t[0]==0:
        t_complete = np.arange(0,t[-1]+T_sample, T_sample)
    else:
        t_complete = t
    q = np.cumsum( g(t_complete,T_symbol,L) )*(T_sample)
    mask = (t_complete >= t[0]) & (t_complete <= (t[-1]+T_sample)) 
    return q[mask]

