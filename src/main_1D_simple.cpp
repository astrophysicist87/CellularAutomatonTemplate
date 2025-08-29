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

  // - number of events to evolve
  constexpr size_t number_of_histories = 1;

  // - how many timesteps per evolution
  constexpr int generations_per_history = 150;

  // - if in PERTURBATIONS mode, how many to implement per history
  constexpr size_t number_of_perturbations_per_history = 0;

  // - grid size
  constexpr size_t size = 2 * generations_per_history;

  // initialize grid (with single perturbation in center cell)
  NDarray<int> grid( size );
  grid( size / 2 ) = 1;

  //============================================================================
  CellularAutomaton<D> ca( rule, grid );

  // run the simulation
  ca.evolve( generations_per_history );

  // output history
  ca.output_history_to_HDF5(0, hdf5Settings::OutputMode::Sequential);
  //============================================================================

  return 0;
}
