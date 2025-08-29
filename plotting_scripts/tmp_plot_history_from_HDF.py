import h5py as h5
import numpy as np
import matplotlib
#matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.animation as animation
from mpl_toolkits.axes_grid1 import make_axes_locatable
import os, sys, time

#########################################################################################
# load arguments
infilename = sys.argv[1]
#outfilename = sys.argv[2]

f = h5.File(infilename, 'r')
#event = f['Event']
#event_keys = list(event.keys())
#n_timesteps = len(event_keys)

fig = plt.figure(figsize=(6,6), dpi=125)
ax = fig.add_subplot(111)


#########################################################################################
def plot():
    history = f['Events']['Run_0']['history']

    grid = np.array(history)[0]

    im = ax.matshow(grid, cmap='binary', origin='lower')

    ax.set_xlabel(r'$x$', fontsize=24)
    ax.set_ylabel(r'$y$', fontsize=24)
    ax.tick_params(axis='x', labelsize=20)
    ax.tick_params(axis='y', labelsize=20)
    
    # Set the ticks to be at the center of the cells
    ax.set_xticks(np.arange(0, grid.shape[1], 1)+0.5)
    ax.set_yticks(np.arange(0, grid.shape[0], 1)+0.5)
    
    # Add grid lines
    ax.grid(color='black', linestyle='-', linewidth=1)

    #ax.set_xticks([])
    #ax.set_yticks([])

    plt.show()

    #plt.savefig('my_plot' + f"{i:0{4}d}" + '.png', bbox_inches='tight')

    return



#########################################################################################
def main():
    plot()

    print('Finished everything.')

    return 0

  
#########################################################################################
if __name__== "__main__":
    main()

