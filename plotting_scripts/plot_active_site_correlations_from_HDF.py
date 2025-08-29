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

#====================================================================
def get_all_active_site_correlations():
    # first, figure out minimum array size
    min_array_size = np.amin(np.array([event[run]['active_site_correlations'].size for run in event.keys()]))
    print('min_array_size =', min_array_size)
    return np.array([event[run]['active_site_correlations'][:min_array_size] for run in event.keys()])


#########################################################################################
def make_plot(data):
    fig = plt.figure(figsize=(6,6), dpi=125)
    ax = fig.add_subplot(111)

    #ax.clear()

    ax.set_xscale('log')
    ax.set_yscale('log')
    
    average_data = np.average(data, axis=0).astype(int)
    
    bins = np.arange(len(average_data))
    
    print(bins)
    print(average_data)
    
    plotData = np.c_[ bins, average_data ]
    plotData = plotData[plotData[:,1]>0]
    
    ax.plot(plotData[:,0], plotData[:,1])
    ax.plot(plotData[:,0], 0.4*plotData[:,0]**0.7)
    ax.plot(plotData[:,0], 0.15*plotData[:,0]**1.0)

    #ax.set_xlim(left=10)
    ax.set_xlabel(r'$r$', fontsize=24)
    ax.set_ylabel(r'$D(r)$', fontsize=24)
    ax.tick_params(axis='x', labelsize=20)
    ax.tick_params(axis='y', labelsize=20)
        
    plt.show()
        
    return



#########################################################################################
def main():
   
    s = get_all_active_site_correlations()
    
    make_plot( s )

    print('Finished everything.')

    return 0

  
#########################################################################################
if __name__== "__main__":
    main()


