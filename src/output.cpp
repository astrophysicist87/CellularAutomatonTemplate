#ifndef OUTPUT_CPP
#define OUTPUT_CPP
#include "CellularAutomaton.h"

//==========================================================================
// function to print current grid to standard out
template<size_t N>
void CellularAutomaton<N>::print_grid(size_t gen)
{
  if constexpr (N == 1)
  {
    // Print the current generation
    std::cout << "Generation " << gen << ": ";
    for (size_t cell : grid_.data())
      std::cout << cell << " ";
    std::cout << std::endl;
  }
  else
  {
    // Print the current generation
    std::cout << "========================================"
                 "========================================\n";
    std::cout << "Generation " << gen << ":\n\t";
    std::vector<int> next_grid = grid_.data();
    std::vector<size_t> dims = grid_.dimensions();
    int xsize = static_cast<int>( dims[0] );
    int ysize = static_cast<int>( dims[1] );
    for (size_t iy = 0; iy < ysize; ++iy)
    {
      for (size_t ix = 0; ix < xsize; ++ix)
        std::cout << grid_(ix, iy) << " ";
      std::cout << "\n\t";
    }
    std::cout << std::endl << std::endl;
    std::cout << "Entropy = " << current_integrated_local_entropy << std::endl;
    std::cout << std::endl << std::endl;
  }
}

//==========================================================================
// public function to set HDF5 filename
template<size_t N>
void CellularAutomaton<N>::set_HDF5_filename()
{
  using namespace string_converter;

  // set filename
  string hdf5_output_filename = "./history_" + std::to_string(N) + "D_rule"
                                + get_zero_padded( rule_, 6 ) + ".h5";
  // create and initialize
  hdf5_file.set_filename( hdf5_output_filename );
}

//==========================================================================
// public function to initialize HDF5 file
template<size_t N>
void CellularAutomaton<N>::initialize_HDF5()
{
  using namespace string_converter;

  // set filename
  string hdf5_output_filename = "./history_" + std::to_string(N) + "D_rule"
                                + get_zero_padded( rule_, 6 ) + ".h5";
  // create and initialize
  hdf5_file.initialize( hdf5_output_filename, {rule_}, {"rule"} );
}

//==========================================================================
// output full grid history to dataset in HDF5 file
template<size_t N>
void CellularAutomaton<N>::output_history_to_HDF5(
                            size_t current_history,
                            hdf5Settings::OutputMode mode )
{
  using namespace hdf5Settings;
  using namespace string_converter;

  // create and initialize automatically for first history
  // if running in OutputMode::Sequential
  // (if running in OutputMode::Parallel, this must be done explicitly from the
  //  client / caller function)
  if ( mode == OutputMode::Sequential )
  {
    if ( current_history == 0 )
      initialize_HDF5();
  }

  // get size of flattened history vector from number of timesteps
  const size_t number_of_timesteps = history_.size();
  const size_t grid_size = grid_.data().size();

  // set up vector containing history to export
  vector<int> flat_history( grid_size * number_of_timesteps );
  auto history_dimensions = grid_.dimensions();
  history_dimensions.insert(history_dimensions.begin(), number_of_timesteps);

  // fill flattened history vector
  for (size_t timestep = 0; timestep < number_of_timesteps; ++timestep)
    std::copy_n( history_[timestep].data().cbegin(),
                   grid_size,
                   flat_history.begin() + timestep * grid_size );

  // fill flattened activitiy-at-stasis history vector
  vector<size_t> aas_dimensions = { activity_at_stasis_history_.size(),
                                    activity_at_stasis_history_.front().size()};
  vector<size_t> flat_aas_history(aas_dimensions[0] * aas_dimensions[1]);
  for (size_t i = 0; i < aas_dimensions[0]; ++i)
  for (size_t j = 0; j < aas_dimensions[1]; ++j)
    flat_aas_history[i * aas_dimensions[1] + j]
      = activity_at_stasis_history_[i][j];

  // set frame name to contain dataset in HDF5 file
  const int width = std::ceil(std::log10(max_histories));
  string frame_name = "/Run_" + get_zero_padded( current_history, width );

  //----------------------------------------------------------------------------
  #ifdef TRACK_ACTIVE_SITE_CORRELATIONS
    std::vector<size_t> correlations = compute_correlations();
  #else
    std::vector<size_t> correlations{};
  #endif
  //----------------------------------------------------------------------------

  //============================================================================
  // save to file

  // these are the datasets to export
  std::vector<HDF5_dataset_var> datasets_to_export;
  datasets_to_export.push_back( HDF5_dataset<int>{
                                  flat_history, history_dimensions,
                                  "history" } );
  datasets_to_export.push_back( HDF5_dataset<double>{
                                  entropy_history_, {entropy_history_.size()},
                                  "entropy_history" } );
  datasets_to_export.push_back( HDF5_dataset<size_t>{
                                  activity_history_, {activity_history_.size()},
                                  "activity_history" } );
  datasets_to_export.push_back( HDF5_dataset<size_t>{
                                  flat_aas_history, aas_dimensions,
                                  "activity_at_stasis_history" } );
  datasets_to_export.push_back( HDF5_dataset<size_t>{
                                  perturbation_duration_,
                                  {perturbation_duration_.size()},
                                  "perturbation_duration" } );
  datasets_to_export.push_back( HDF5_dataset<size_t>{
                                  correlations, {correlations.size()},
                                  "active_site_correlations" } );

  // output the datasets here
  hdf5_file.output_history( datasets_to_export, frame_name );

  // increment history counter
  // ++current_history;
}

#endif
