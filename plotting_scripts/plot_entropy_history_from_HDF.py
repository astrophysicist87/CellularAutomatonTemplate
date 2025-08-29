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
event = f['Events']
event_keys = list(event.keys())
n_timesteps = len(event_keys)

fig = plt.figure(figsize=(6,6), dpi=125)
ax = fig.add_subplot(111)

#====================================================================
def get_entropy_histories():
    return np.array([event[run]['entropy_history'] for run in event.keys()])


#====================================================================
def get_activity_histories():
    return np.array([event[run]['activity_history'] for run in event.keys()])


#====================================================================
def make_plot(s):
    y = np.average(s, axis=0)
    x = np.arange(len(y))
    plt.plot(x, y, color='blue', label='Data')

    error = np.std(s, axis=0)/np.sqrt(len(s))
    plt.fill_between(x, y - error, y + error, color='lightblue', alpha=0.4, label='Error Band')

    #plt.title(r'$t = %(t)d$'%{'t': t})
    ax.set_xlabel(r'$t$', fontsize=24)
    ax.set_ylabel(r'$s$', fontsize=24)
    #ax.set_ylim(0, np.log(2))
    ax.tick_params(bottom=True, labelbottom=True, top=False, labeltop=False)
    ax.tick_params(axis='x', labelsize=20)
    ax.tick_params(axis='y', labelsize=20)
    
    plt.tight_layout()
    
    #plt.savefig('my_plot' + f"{i:0{4}d}" + '.png', bbox_inches='tight')


#########################################################################################
def main():
    #s = get_entropy_histories()
    s = get_activity_histories()
    #print('s.shape =', s.shape)
    #plt.show()
    
    make_plot(s)
    plt.show()

    print('Finished everything.')

    return 0

  
#########################################################################################
if __name__== "__main__":
    main()


