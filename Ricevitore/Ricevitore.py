import pickle, os
import numpy as np
from Modulatore.Modulatore import fasi_possibili
from ImpostazioneSistema.utilities import *
from ImpostazioneSistema.generate_fwaveform import next_state
from Modulatore.Modulatore import modulate_signal
from scipy.signal import lfilter, butter, sosfilt
from scipy.fft import fft, ifft, fftfreq
# from matplotlib import pyplot as plt

def lowpass(x, f_cutoff, fs):
    # sos= butter(10, f_cutoff, fs=fs, btype='low', analog=False,output='sos')
    # filtered = sosfilt(sos, x)
    # return filtered
    Xf = fft(x)
    f = fftfreq(len(x),1/fs)

    Yf = Xf
    Yf[(f<-f_cutoff) | (f>f_cutoff)] = 0

    return ifft(Yf, len(x))

def CPM_energy(a, T_sample):
    _,segnale_ideale = modulate_signal(len(a), a)
    Es = (segnale_ideale@segnale_ideale.T)*T_sample
    return Es




def receive_signal(r, N, debug=False):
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

    #######################################
    #          Demodulazione QAM          #
    #######################################
    t = np.arange(len(r))*T_sample
    u = 2 * r * np.cos(2*np.pi*f_0*t)
    v = -2 * r * np.sin(2*np.pi*f_0*t)

    irp = lowpass(u, 2/T_symbol, 1/T_sample) # Via in fase
    irq = lowpass(v, 2/T_symbol, 1/T_sample) # Via in quadratura
    irp = irp.real
    irq = irq.real
    # np.save('invilup_r.npy',irp+1j*irq)

    if debug:
        # debug: prende direttamente l'inviluppo generato dal modulatore
        i=np.load('invilup.npy')
        irp = i.real
        irq = i.imag

    #######################################
    #          VITERBI ALGORITHM          #
    # Find the sequenze that maximize the #
    # correlation metrics.                #
    #######################################
    stati = np.array(list(f_p.keys()))
    stati = stati[:,1:]
    stati = np.array( [tuple(j) for j in set([tuple(x) for x in stati])] ) # Stati possibili

    initial_state = tuple([1]*(L-1)+[0])
    
    stati_precedenti = {initial_state:[[],0.0]} # {stato:[[optimal path], metrica]}
    N_sample = int(T_symbol/T_sample)

    N_windows = int(len(r)/N_sample)-N+1

    sequenza_completa = []
    for m in np.arange(0,N_windows):
        low_wind = m
        hi_wind = m+N

        for n in np.arange(low_wind,hi_wind):
            # step n-esimo
            stati_futuri={}
            for stato_precedente, stato_precedente_info in stati_precedenti.items():
                for simbolo in simboli:
                    # Calcolo incremento di metrica
                    incremento_metrica = (irp[n*N_sample:(n+1)*N_sample] @ f_p[tuple([simbolo]+list(stato_precedente))].T)*T_sample + (irq[n*N_sample:(n+1)*N_sample] @ f_q[tuple([simbolo]+list(stato_precedente))].T)*T_sample
                    # Aggiornamento dello stato. 
                    stato_futuro = next_state(stato_precedente,simbolo,parametri['j'],parametri['m'], phase_list=fasi)

                    if (not stato_futuro in stati_futuri.keys()) or (stati_futuri[stato_futuro][1]) < (incremento_metrica+stato_precedente_info[1]):
                        stati_futuri[stato_futuro] = [stato_precedente_info[0]+[simbolo], stato_precedente_info[1]+incremento_metrica]
            
            stati_precedenti = stati_futuri.copy()

        max_metrica = 0
        sequenza_stimata = []
        for stato, descrizione_stato in stati_precedenti.items():
            if descrizione_stato[1] > max_metrica:
                max_metrica=descrizione_stato[1]
                sequenza_stimata = descrizione_stato[0]
        # Qua ho la sequenza stimata!!!

        if m < N_windows-1:
            sequenza_completa.append(sequenza_stimata[0])
            initial_state = next_state(initial_state,sequenza_completa[-1],parametri['j'],parametri['m'], phase_list=fasi)
            stati_precedenti = {initial_state:[[],0.0]}
        else:
            sequenza_completa += sequenza_stimata

    return np.array(sequenza_completa)


def receive_signal_optimal(r,T_symbol,T_sample,N):
    N_sample = int(T_symbol/T_sample)
    n_symbols = int(len(r)/N_sample)
    decoded_sequence = []

    for n in np.arange(n_symbols-N):
        partial_decoded = receive_signal(r[n*N*N_sample:(n+1)*N*N_sample], N)
        decoded_sequence.append(partial_decoded[0])
        print(decoded_sequence)
    decoded_sequence+=receive_signal(r[(n_symbols-N-1)*N*N_sample:], N)
    return decoded_sequence

from ImpostazioneSistema.generate_fwaveform import all_combination
from Modulatore.Modulatore import modulate_signal
def receive_signal_exaustive(r,debug=False):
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

    N_sample = int(T_symbol/T_sample)
    n_symbols = len(r)/N_sample
    possibili_seq = all_combination(simboli,n_symbols)
    correlazione_max = 0
    estimated_seq = None

    for sequenza in possibili_seq:
        _,segnale_ideale = modulate_signal(n_symbols,a=sequenza)
        correlazione = (r@segnale_ideale.T)*T_sample
        print(correlazione, ', ', sequenza)
        if correlazione > correlazione_max:
            estimated_seq = sequenza.copy()
            correlazione_max = correlazione
    return estimated_seq

if __name__ =='__main__':
    s = np.load('signal.npy')
    receive_signal(s, len(s))