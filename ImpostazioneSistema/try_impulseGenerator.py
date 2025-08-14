import numpy as np
from matplotlib import pyplot as plt
from generate_impulse import qimpulse

T_symbol = 1e-6
T_sample = 1e-9
impulse_waveform = qimpulse(T_sample, T_symbol, L=1)

plt.plot(np.arange(0,T_sample*len(impulse_waveform), T_sample)[0:-1],impulse_waveform)
plt.show()
