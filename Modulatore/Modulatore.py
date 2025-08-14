#######################################################################################
# In questo file andiamo a simulare la generazione del segnale da inviare sul
# canale. La sequenza di simboli viene generata automaticamente (con simboli
# equiprobabili) e successivamente salvata nel file sequence.npy per poter valutare le
# prestazioni del sistema. Il parametro length si riferisce alla lunghezza della
# sequenza di simboli da generare.
# Il segnale generato viene salvato anch'esso nel file signal.npy 
#######################################################################################

import pickle
import os
from ImpostazioneSistema.utilities import *
from ImpostazioneSistema.generate_fwaveform import fasi_possibili, closer, next_state
import random
import numpy as np
from matplotlib import pyplot as plt
from scipy.fft import fft, ifft,fftshift, fftfreq

def modulate_signal(length, a=None):
    # Lettura delle forme d'onda già precostruite per modulatore e demodulatore. I
    # parametri chiaramente sono già stati settati nella generazione (h, T_symbol, T_sample)
    f_p = {}
    f_q = {}
    with open(os.path.join(os.path.dirname(__file__), os.pardir,'f_p.pkl'), 'rb') as f:
        f_p = pickle.load(f)
    with open(os.path.join(os.path.dirname(__file__), os.pardir,'f_q.pkl'), 'rb') as f:
        f_q = pickle.load(f)

    # lettura dei possibili simboli e dei parametri di modulaizione
    simboli = read_symbols(file_name=os.path.join(os.path.dirname(__file__), os.pardir,'symbols.configurations'))
    # M = len(simboli)
    parametri = read_parameter(file_name=os.path.join(os.path.dirname(__file__), os.pardir,'modulation_parameter.configurations'))
    f_0 = parametri['f_0']
    T_symbol = parametri['T_symbol']
    T_sample = parametri['T_sample']
    L=parametri['L']
    h=parametri['j']/parametri['m']

    fasi = fasi_possibili(parametri['j'], parametri['m'])

    sequenza=[]
    Xp=[]
    Xq=[]
    # Stato iniziale si suppone essere tutti i simboli uguali a 1 e fase
    # iniziale uguale a 0.
    stato = [1]*(L)
    stato.append(len(fasi)-1)
    stato = tuple(stato)
    # fase_corrente = fasi[0]

    sequenza_stati = []
    if not a is None:
        sequenza = a
        for ak in a:
            stato = next_state(stato,ak,parametri['j'],parametri['m'],fasi)
            Xp += list(f_p[stato])
            Xq += list(f_q[stato])
    else:
        for k in np.arange(length):
            # nuovo simbolo in sequenza
            sequenza.append(random.choice(simboli))

            stato = next_state(stato,sequenza[-1],parametri['j'],parametri['m'],fasi)
            sequenza_stati.append(stato)
            Xp += list(f_p[stato])
            Xq += list(f_q[stato])
    
    # np.save('stati_mod.npy',np.array(sequenza_stati))
    Xp = np.array(Xp)
    Xq = np.array(Xq)
    t = np.arange(len(Xp))*T_sample
    # np.save('invilup.npy',Xp+1j*Xq)
    s = Xp*np.cos(2*np.pi*f_0*t) - Xq*np.sin(2*np.pi*f_0*t)
    
    np.save('signal.npy',s)
    np.save('sequence.npy',sequenza)
    return np.array(sequenza), np.array(s)

if __name__ == '__main__':
    seq, sig = modulate_signal(10000)
    
    parametri = read_parameter(file_name=os.path.join(os.path.dirname(__file__), os.pardir,'modulation_parameter.configurations'))
    f_0 = parametri['f_0']
    T_symbol = parametri['T_symbol']
    T_sample = parametri['T_sample']

    t = np.arange(len(sig))*T_sample
    plt.plot(t,sig)
    plt.title('CPM signal')
    plt.xlabel('time [s]')
    plt.ylabel('s(t)')
    plt.show()

    spectra = np.abs(fft(sig))**2
    spectra = spectra/np.max(spectra)
    # plt.plot(spectra)
    # plt.show()
    f = fftfreq(len(sig), T_sample)
    # plt.plot(f,10*np.log10(spectra))
    window = (f>f_0) & (f<(f_0+3*1/T_symbol))
    # window = [True]*len(f)
    plt.plot(f[window]*T_symbol,spectra[window])
    plt.title('CPM power density spectra [dB]')
    plt.xlabel('f T_s')
    plt.ylabel('S(f)')
    plt.show()