###############################################################################
# Questo file ha la funzione di generare e salvare un dizionario contenente   #
# tutte le possibili forme d'onda f_ e f_q per i simboli dati e per l'impulso #
# dato.                                                                       #
###############################################################################

import numpy as np
from ImpostazioneSistema.utilities import *
from ImpostazioneSistema.generate_impulse import *
import pickle
import os

def fasi_possibili(j,m): # VERIFICATO
    p = m if j%2==0 else 2*m
    return np.arange(p)*2*np.pi/p

def closer(x, possible_x): # VERIFICATO
    x=x%(2*np.pi)
    distances = np.abs(possible_x - x)
    return np.argmin(distances)

def next_state(current_state, symbol, j,m, phase_list=None): # VERIFICATO
    isLone = False
    if phase_list is None:
        phase_list = fasi_possibili(j,m)

    if len(current_state)==1:
        current_state = [symbol]+list(current_state)
        isLone = True
    else:
        current_state = list(current_state)

    new_state = current_state
    actual_phase = phase_list[current_state[-1]]
    new_phase = (actual_phase + j/m*np.pi*current_state[-2])%(2*np.pi)
    new_state[-1] = closer(new_phase,phase_list)

    new_state[1:-1] = current_state[:-2]
    new_state[0] = symbol

    if isLone:
        return tuple(new_state[1:])
    return tuple(new_state)


def ac_R(list, length): # VERIFICATO INDIRETTAMENTE (da all_combination)
    if length == 1:
        return [[x] for x in list] 
    else:
        result = []
        for element in list:
            sublist = ac_R(list, length-1)
            for sub in sublist:
                # sub_backup=sub
                sub.append(element)
                result.append(sub)
            # result.append(sublist)
        return result

def all_combination(list, length): # VERIFICATO
    result = []
    return ac_R(list,length)

def fwaveform(impulse): # VERIFICATO: le forme d'onda sono a inviluppo costante
    fwaveforms_p = {} # dizionari con chiave [a_k, sigma_k]
    fwaveforms_q = {}

    q=qimpulse

    simboli = read_symbols(file_name=os.path.join(os.path.dirname(__file__), os.pardir,'symbols.configurations'))
    M = len(simboli)
    parametri = read_parameter(file_name=os.path.join(os.path.dirname(__file__), os.pardir,'modulation_parameter.configurations'))
    h = parametri['j']/parametri['m']
    T_symbol = parametri['T_symbol']
    T_sample = parametri['T_sample']
    L=parametri['L']

    # contiene tutte le combinazioni simbolo stato senza tutte le combinazioni
    # di fasi
    chiavi_partial = all_combination(simboli, L) 

    # Possibili fasi
    fasi = fasi_possibili(parametri['j'], parametri['m'])
    p = len(fasi)
    # fasi = np.around(fasi,10)

    chiavi = []
    for chiave in chiavi_partial:
        for fase in range(p):
            element = chiave.copy()
            element.append(fase)
            chiavi.append(element)
            # chiavi.append(fase)

    # A questo punto abbiamo tutte le chiavi utili (combinazioni simbolo
    # corrente, stato con L-1 simboli precedenti e fase espressa come numero da
    # 0 a p-1). Per ognuna di queste chiavi
    # vanno generate le forme f_p e f_q.

    # Ogni forma d'onda è caratteristica del simbolo nel suo tempo di simbolo
    N_sample = int(T_symbol/T_sample)
    t = np.arange(N_sample)*T_sample 

    for chiave in chiavi:
        somma = 0
        for j in np.arange(1,L):
            somma += chiave[j]*q(t+j*T_symbol, T_symbol, L=L, g=impulse)
        
        phi = 2*np.pi*h*chiave[0]*q(t, T_symbol, L=L, g=impulse)+2*np.pi*h*somma + fasi[chiave[-1]]
        fwaveforms_p[tuple(chiave)] = np.cos(phi)
        fwaveforms_q[tuple(chiave)] = np.sin(phi)

    # Salvataggio delle forme d'onda per futuri usi
    with open("f_p.pkl","wb") as f_p_file:
        pickle.dump(fwaveforms_p,f_p_file)
    with open("f_q.pkl","wb") as f_q_file:
        pickle.dump(fwaveforms_q,f_q_file)
    


if __name__ == '__main__':
    fwaveform(LREC)