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
outfilename = sys.argv[2]

f = h5.File(infilename, 'r')
history = None

fig = plt.figure(figsize=(6,6), dpi=125)
ax = fig.add_subplot(111)

#div = make_axes_locatable(ax)
#cax = div.append_axes('right', '5%', '5%')
#xmin, xmax, ymin, ymax = -12, 12, -12, 12
#n = 51


#########################################################################################
#fontColor = 'white' if quantity == "temperature" else 'black'

#data = None
#maximum = None
#minimum = None
#cbar = None
#im = ax.imshow(np.zeros((n,n)))


#########################################################################################
def init():
    grid = history[0]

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


    return [im]


#########################################################################################
def animate(i):
    ax.clear()

    grid = history[i]

    im = ax.matshow(grid, cmap='binary', origin='lower')

    ax.set_xlabel(r'$x$', fontsize=24)
    ax.set_ylabel(r'$y$', fontsize=24)
    ax.tick_params(axis='x', labelsize=20)
    ax.tick_params(axis='y', labelsize=20)
    
    # Set the ticks to be at the center of the cells
    #ax.set_xticks(np.arange(0, grid.shape[1], 1)+0.5)
    #ax.set_yticks(np.arange(0, grid.shape[0], 1)+0.5)
    
    # Add grid lines
    #ax.grid(color='black', linestyle='-', linewidth=1)
    
    plt.title(f'$t = {i}$')
    
    #plt.savefig('my_plot' + f"{i:0{4}d}" + '.png', bbox_inches='tight')
    
    return [im]



#########################################################################################
def main():
    global history
    #global cbar, outfilename
    #plt.margins(0, 0)
    #fig.subplots_adjust(left=0, bottom=0, right=1, top=1, wspace=None, hspace=None)
    
    for iKey, run_key in enumerate(f['Events'].keys()):
        print('Animate run', iKey, 'of', len(f['Events'].keys()))
        history = np.array(f['Events'][run_key]['history'])
        print('history.shape =', history.shape)
        
        print('Make animation')
        ani = animation.FuncAnimation(fig, animate, np.arange(len(history)), \
                                      init_func=init, blit=True)
        
        print('Make writer')
        FFwriter = animation.FFMpegWriter(fps=1, extra_args=['-vcodec', 'libx264'])

        print('Save to', outfilename)
        ani.save( outfilename, writer=FFwriter )
        #savefig_kwargs={'bbox_inches' : 'tight'}
        #{'bbox_extra_artists':(cbar,), 'bbox_inches':'tight'}
        
        print('Done')
        #plt.show()

    print('Finished everything.')

    return 0

  
#########################################################################################
if __name__== "__main__":
    main()

