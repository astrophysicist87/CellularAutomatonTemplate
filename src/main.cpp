#include <array>
#include <iostream>
#include <random>
#include <vector>

#ifdef _OPENMP
  #include <omp.h>
#endif

#include "CellularAutomaton.h"
#include "Checks.h"

using namespace std;

int main()
{
  // check compilation settings
  checks::compilation_settings();

  // dimension of grid
  constexpr int D = 1;

  // choose simulation specifications
  // - rule type (1D rules)
  constexpr int rule = 30; // noteworth 1D rule
  // - rule type (2D rules)
  // constexpr int rule = 224; // Conway's Game of Life (GoL)
  // constexpr int rule = 261632; // Majority rule

  // - grid size
  constexpr size_t size = 300;

  // - number of events to evolve
  constexpr size_t number_of_histories = 1;

  // - how many timesteps per evolution
  constexpr int generations_per_history = 150;

  // - if in PERTURBATIONS mode, how many to implement per history
  constexpr size_t number_of_perturbations_per_history = 0;


  // set buffer for grid
  // - if using absorbing boundary conditions, no buffer needed since cells
  //   outside of grid are always forced to be zero (empty)
  // - if using open boundary conditions, ensure that the initial grid is big
  //   enough to accommodate all future generations
  //   (all buffer cells are initially empty, i.e., set to zero)
  // - otherwise, just pick a value for the buffer width, assuming periodic
  //   boundary conditions (default is width zero)
  constexpr int buffer = []()
                         {
                          if constexpr (BOUNDARY_CONDITIONS == "Absorbing")
                            return 0;
                          else if constexpr (BOUNDARY_CONDITIONS == "Open")
                            return generations_per_history;
                          else
                            return 0;
                         }();


  // initialize grid
  std::array<size_t, D> grid_dimensions = [D]()
                                          {
                                            if constexpr (D == 1)
                                              return std::array<size_t, 1>{size};
                                            else
                                              return std::array<size_t, 2>{size, size};
                                          }();

  //============================================================================
  //============================================================================
  // execute this block if OpenMP is not enabled
  //============================================================================
  //============================================================================
  #ifndef _OPENMP
    // create cellular automaton object
    CellularAutomaton ca( rule, grid_dimensions, buffer );

    // run the simulation in the appropriate mode
    if constexpr (SIMULATION_MODE == "HISTORIES")
    {
      // generate histories with require specifications and output to HDF5
      ca.run_histories( generations_per_history, number_of_histories );
    }
    else
    {
      // run perturbation analysis
      ca.run_histories_with_perturbations( number_of_perturbations_per_history,
                                           number_of_histories );
    }
  //============================================================================
  //============================================================================
  // otherwise, if OpenMP is enabled, do this instead
  //============================================================================
  //============================================================================
  #else
    using namespace hdf5Settings;

    // generate histories with require specifications and output to HDF5
    size_t outputHistories{0};
    #pragma omp parallel for schedule(guided)
    for (size_t iHistory = 0; iHistory < number_of_histories; iHistory++)
    {
      // Stopwatch sw;
      // sw.Start();

      // create local cellular automaton object
      CellularAutomaton ca( rule, grid_dimensions, buffer );

      // sw.Stop();
      // std::cout << "Finished initialization in " << sw.PrintTime() << " s.\n";
      // sw.Reset();
      // sw.Start();

      // need this to get correct naming in HDF5 file
      ca.set_max_histories( number_of_histories );

      if constexpr (SIMULATION_MODE == "HISTORIES")
      {
        // run single history
        ca.run_history( generations_per_history );
      }
      else
      {
        // run single history with perturbations
        ca.run_history_with_perturbations(number_of_perturbations_per_history);
      }

      // sw.Stop();
      // std::cout << "Finished running history in " << sw.PrintTime() << " s.\n";
      // sw.Reset();
      // sw.Start();

      // output resulting evolution as dataset to HDF5 file
      #pragma omp critical
      {
        // only initialize on first iteration (otherwise just set filename)
        if (outputHistories == 0)
          ca.initialize_HDF5();
        else
          ca.set_HDF5_filename();

      // sw.Stop();
      // std::cout << "Finished initializing HDF5 in " << sw.PrintTime() << " s.\n";
      // sw.Reset();
      // sw.Start();

        ca.output_history_to_HDF5(iHistory, OutputMode::Parallel);
        outputHistories++;

      // sw.Stop();
      // std::cout << "Finished outputting to HDF5 in " << sw.PrintTime() << " s.\n";
      // sw.Reset();
      // sw.Start();

      }

    }
  #endif
  //============================================================================
  //============================================================================

  return 0;
}
