from scipy.signal import lfilter, butter, sosfilt
import numpy as np


def read_symbols (file_name='symbols.configurations'):
    alphabet = []
    with open(file_name, 'rt') as symbols_file:
        lines=symbols_file.readlines()
    alphabet = [int(i) for i in lines]

    return alphabet

def read_parameter(file_name='modulation_parameter.configurations'):
    with open(file_name, 'rt') as configurations_file:
        lines=configurations_file.readlines()
    
    result = {}
    for line in lines:
        splitted=line.split('=')
        try:
            result[splitted[0]]=int(splitted[1])
        except ValueError:
            result[splitted[0]]=float(splitted[1])

    return result

def lowpass(x, f_cutoff, fs):
    # b,a= butter(5, 2*np.pi*f_cutoff, fs=fs, btype='low', analog=False)
    sos = butter(10, f_cutoff, fs=fs, btype='low', output='sos')
    return sosfilt(sos,x)

def set_parameters(j, m, T_symbol, T_sample, L, f_0, M):
    with open('modulation_parameter.configurations','wt') as fd:
        print('j=',j,file=fd)
        print('m=',m,file=fd)
        print('T_symbol=',T_symbol,file=fd)
        print('T_sample=',T_sample,file=fd)
        print('L=',L,file=fd)
        print('f_0=',f_0,file=fd)
        print('M=',M,file=fd)

    alph = np.arange(1,2*M,2)-M
    with open('symbols.configurations','wt') as fd:
        for el in alph:
            print(el, file=fd)