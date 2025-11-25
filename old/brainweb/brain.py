# https://brainweb.bic.mni.mcgill.ca/cgi/brainweb1
# t1_icbm_normal_1mm_pn3_rf20.rawb
# Visualize the brain using matplotlib

import os
import numpy as np 
import matplotlib.pyplot as plt

# Load the brain data
brain_data = np.fromfile('t1_icbm_normal_1mm_pn3_rf20.rawb', dtype='uint8')
brain_data = brain_data.reshape([181, 217, 181])

