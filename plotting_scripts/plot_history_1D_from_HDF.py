import h5py as h5
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
import sys

plt.rcParams['image.cmap'] = 'binary'

#########################################################################################
def main():

    fig = plt.figure(figsize=(10, 5), dpi=125)
    ax = fig.add_subplot(111)

    infilename = sys.argv[1]
    f = h5.File(infilename, 'r')
    # for iKey, run_key in enumerate(f['Events'].keys()):
    history = f['Events']['Run_0']['history']

    ax.matshow(history)
    ax.axis(False);

    plt.show()

    print('Finished everything.')

    return 0

  
#########################################################################################
if __name__== "__main__":
    main()


