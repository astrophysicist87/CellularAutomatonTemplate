#ifndef CELLULARAUTOMATON_H
#define CELLULARAUTOMATON_H

#include <algorithm>
#include <array>
#include <cmath>
#include <deque>
#include <iostream>
#include <numeric>
#include <vector>

#include "GridGenerator.h"
#include "interface_to_HDF5.h"
#include "ndarray.h"
#include "stopwatch.h"

using namespace nd_array;

namespace hdf5Settings
{
  enum class OutputMode { Sequential, Parallel };
}

template<size_t N>
class CellularAutomaton
{
  private:

    //--------------------------------------------------------------------------
    // compile-time initializations
    // - set verbosity
    #ifdef VERBOSE
      static constexpr auto verbose{VERBOSE};
    #else
      static constexpr auto verbose{0};
    #endif
    // - set whether to save full evolution history
    #ifdef SAVE_HISTORY
      static constexpr auto save_history{true};
    #else
      static constexpr auto save_history{false};
    #endif
    static constexpr auto boundary_conditions_type{BOUNDARY_CONDITIONS};
    static constexpr bool limit_recent_history{false};
    static constexpr size_t max_recent_history{20};

    bool hdf5_file_created{false};
    size_t current_timestep{0};
    // size_t current_history{0};
    size_t max_histories{1};

    int rule_{};
    size_t buffer_{};  // needed to enable proper reset when buffer is used
    size_t cumulative_activity_{};
    size_t steady_state_period_{};
    double current_integrated_local_entropy{};

    std::array<size_t, N> initialized_dimensions_{};

    NDarray<int> grid_{};
    std::vector<NDarray<int>> history_{};
    std::deque<std::vector<int>> recent_history_{};
    std::vector<double> entropy_history_{};
    std::vector<size_t> activity_history_{};
    std::vector<std::vector<size_t>> activity_at_stasis_history_{};
    std::vector<size_t> perturbation_duration_{};

    interface_to_HDF5 hdf5_file;

    //==========================================================================
    #ifdef TRACK_ENTROPY
    // tabulates array of possible entropy values for efficiency
    template<int D>
    std::array<double, D + 1> get_entropy_array()
    {
      std::array<double, D + 1> entropy{};
      for (int i = 1; i <= D - 1; ++i)
      {
        double f = i / static_cast<double>(D);
        entropy[i] = (1.0 - f) * log(1.0 - f) + f * log(f);
      }
      return entropy;
    }
    #endif
    //==========================================================================


    //==========================================================================
    // function to print current grid to standard out
    void print_grid(size_t gen);

    //==========================================================================
    // computes contribution to event activity from two consecutive timesteps
    size_t activity( const auto & grid1, const auto & grid2 );

    //==========================================================================
    // function to update a grid by one generation
    void update_grid_1D();  // 1D
    void update_grid_2D();  // 2D
    inline void update_grid()  // generic
    {
      if constexpr ( N == 1 )
        update_grid_1D();
      else
        update_grid_2D();
      // increment the current timestep
      current_timestep++;
    }

    //--------------------------------------------------------------------------
    #ifdef TRACK_ACTIVE_SITE_CORRELATIONS
    auto compute_correlations();
    #endif
    //--------------------------------------------------------------------------

    //==========================================================================
    // function to check whether stasis reached (allows for short-period
    // repetition as well as strict "equilibrium")
    inline bool stasis_reached()
    {
      size_t current_recent_grid{0};
      for (auto it = recent_history_.rbegin();
                it != recent_history_.rend();
              ++it)
      {
        if (*it == grid_.data())
        {
          if constexpr (verbose > 0)
          {
            std::cout << "Stasis reached!  Most recent identical grid has index "
                      << current_recent_grid << " and tally "
                      << std::reduce(it->begin(), it->end()) << std::endl;
            // std::cout << "\nCurrent grid:";
            // for (const auto & cell: grid_.data()) std::cout << " " << cell;
            // std::cout << "\nMatched grid:";
            // for (const auto & cell: *it) std::cout << " " << cell;
            // std::cout << std::endl;
          }
          steady_state_period_ = current_recent_grid + 1;
          return true;
        }
        current_recent_grid++;
      }
      return false;
    }


  public:

    //==========================================================================
    // constructor (using dimensions to generate random initial grid)
    CellularAutomaton( int rule,
                       std::array<size_t,N> dimensions,
                       size_t buffer = 0 )
    : CellularAutomaton( rule,
                         GridGenerator<N>( {dimensions, buffer} ).random_grid(),
                         buffer )
    {}

    //==========================================================================
    // constructor (using NDarray)
    template <typename T>
    CellularAutomaton( int rule,
                       const NDarray<T> & initial_grid,
                       size_t buffer = 0 )
    : rule_{ rule },
      grid_{ initial_grid }, // initialize grid directly
      buffer_{buffer}
    {
      if (grid_.get_dimension() != N)
      {
        std::cout << "Grid dimension D = " << N
                  << " =/= input dimension" << N << "!" << std::endl;
        std::abort();
      }

      if constexpr (N > 2)
      {
        std::cout << "Grid with dimension D = " << N
                  << " is not supported!" << std::endl;
        std::abort();
      }
      else
      {
        auto grid_dims = grid_.dimensions();
        std::copy( grid_dims.cbegin(), grid_dims.cend(),
                   initialized_dimensions_.begin() );
        // initialized_dimensions_ is only the size of initial non-zero region
        for (auto & dim : initialized_dimensions_) dim -= 2*buffer_;
      }

      if constexpr (verbose > 0)
      {
        std::cout << "Using D = " << N << std::endl;
        std::cout << "Using dimensions =";
        for (auto dim : initialized_dimensions_) std::cout << " " << dim;
          std::cout << std::endl;

        // print grid at this initial timestep
        // print_grid(0);
      }

      // store initial grid and entropy (and always save initial state)
      /*if (save_history)*/ history_.push_back( grid_ );
      recent_history_.push_back( grid_.data() );
      entropy_history_.push_back( current_integrated_local_entropy );
      activity_history_.push_back( 0 );
      activity_at_stasis_history_.push_back({ current_timestep, 0 });
    }

    //==========================================================================
    // function to reset grid to random initial state and clear history
    void reset()
    {
      // generate new random grid
      grid_ = GridGenerator<N>( { initialized_dimensions_,
                                  buffer_ } ).random_grid();

      // clear history (and recent history) and reset to new initial grid
      // (always save initial state)
      history_.clear();
      /*if (save_history)*/ history_.push_back( grid_ );
      recent_history_.clear();
      recent_history_.push_back( grid_.data() );

      // clear / reset entropy history
      entropy_history_.clear();
      entropy_history_.push_back( current_integrated_local_entropy );

      // clear / reset activity history
      activity_history_.clear();
      activity_history_.push_back( 0 );
      cumulative_activity_ = 0;
      activity_at_stasis_history_.clear();
      activity_at_stasis_history_.push_back({ current_timestep, 0 });
      perturbation_duration_.clear();

    }

    void record_history()
    {

      if (save_history) history_.push_back( grid_ );
      recent_history_.push_back( grid_.data() );
      if (limit_recent_history && recent_history_.size() > max_recent_history)
        recent_history_.pop_front();

      entropy_history_.push_back( current_integrated_local_entropy );
      activity_history_.push_back( cumulative_activity_ );

      return;
    }

    //==========================================================================
    // function to evolve some number of generations
    void evolve( size_t generations )
    {
      for (size_t generation = 0; generation < generations; ++generation)
      {
        update_grid();

        record_history();

        // print grid if desired
        if constexpr (verbose > 0)
          print_grid(generation+1);
      }
    }


    //==========================================================================
    // function to evolve until stasis is reached
    void evolve_to_stasis()
    {
      if constexpr (verbose > 0)
      {
        std::cout << "Evolving to stasis:" << std::endl;
      }

      size_t generation_count{0};
      bool stasis_has_been_reached = false;
      do
      {
        // perform update
        update_grid();

        // check for stasis first, then update history
        stasis_has_been_reached = stasis_reached();

        // record change
        if (!stasis_has_been_reached)
          record_history();

        if constexpr (verbose > 0)
        {
          if (generation_count % 100 == 0)
            std::cout << " - completed " << generation_count
                      << " generations; activity info = "
                      << cumulative_activity_ << "\n";
        }
        if (generation_count > 10000)
          std::cout << " - completed " << generation_count
                    << " generations; activity info = "
                    << cumulative_activity_ << "\n";
        generation_count++;

      } while ( !stasis_has_been_reached );

      // record current timestep and activity once stasis has been reached
      activity_at_stasis_history_.push_back({ current_timestep,
                                              activity_history_.back() });

      // record the number of generations that this perturbation survived
      perturbation_duration_.push_back( generation_count );

      // print stasis information if desired
      if constexpr (verbose > 0)
      {
        std::cout << " - stasis reached after "
              << generation_count << " generations!\n"
              << " - obtained steady state with period "
              << steady_state_period_ << "\n";
      }
    }


    //==========================================================================
    void print_header()
    {
      std::string dashes = std::string(50, '-');

      // print header info (maybe move to constructor?)
      std::cout << dashes << "\n"
                << "<<<<<<<<<<    CellularAutomaton v1.0    >>>>>>>>>>\n"
                << dashes << "\n"
                << "Author: Christopher Plumberg\n"
                << "Date: May 15, 2025\n"
                << dashes << "\n"
                << "Settings:\n"
                << "\tRule: " << rule_ << "\n"
                << "\tGrid dimensions (" << N << "D):";
      for (auto dim : initialized_dimensions_ ) std::cout << " " << dim;
      std::cout << "\n"
                << "\tNumber of histories: " << max_histories << "\n"
                // << "\tGenerations per history: " << generations_per_history
                // << "\n"
                << "\tBoundary conditions type: " << boundary_conditions_type
                << "\n"
                << "\tBuffer width: " << buffer_ << "\n"
                << dashes << std::endl;
      return;
    }

    //==========================================================================
    void run_history( int generations_per_history )
    {
      // reset / initialize grid
      reset();

      // evolve initial grid by generations_per_history
      evolve( generations_per_history );
    }

    //==========================================================================
    void run_histories( int generations_per_history,
                         size_t number_of_histories )
    {
      using namespace hdf5Settings;

      // print simulation information
      print_header();

      // --------------------
      // for timing estimates
      Stopwatch sw;

      // loop over desired number of histories to simulate
      max_histories = number_of_histories;
      for (int iHistory = 0; iHistory < max_histories; ++iHistory)
      {
        sw.Reset();
        sw.Start();
        std::cout << " - History " << iHistory << ": " << std::flush;

        // run single history
        run_history( generations_per_history );

        // output resulting evolution as dataset to HDF5 file
        output_history_to_HDF5(iHistory, OutputMode::Sequential);

        sw.Stop();
        std::cout << "finished in " << sw.PrintTime() << "s." << std::endl;
      }
    }

    //==========================================================================
    // choose a random dead cell in current grid and make it alive
    void apply_perturbation()
    {
      auto & g = grid_.data();

      // Record all dead cell indices and randomly choose one
      // (do nothing if all cells are already alive)
      if ( g.size() > std::reduce( g.begin(), g.end() ) )
      {
        // reset to zero for each new perturbation
        cumulative_activity_ = 0;

        // create needed vectors
        std::vector<size_t> cell_to_perturb;
        std::vector<size_t> dead_cells;
        cell_to_perturb.reserve(1);
        dead_cells.reserve(g.size());

        // record indices of all dead cells
        for (size_t cell_index = 0; cell_index < g.size(); cell_index++)
          if (g[cell_index] < 1)
            dead_cells.push_back(cell_index);

        // choose a random one and store it
        std::sample( dead_cells.begin(), dead_cells.end(),
                     std::back_inserter(cell_to_perturb), 1,
                     std::mt19937{std::random_device{}()} );

        // create perturbation at chosen cell
        g[ cell_to_perturb.front() ] = 1;

        // increase cumulative activity to reflect perturbation
        cumulative_activity_++;
      }

      return;
    }

    //==========================================================================
    void run_history_with_perturbations(
          int number_of_perturbations_per_history )
    {
      // reset / initialize grid
      reset();

      // evolve initial grid until total activity is a constant
      evolve_to_stasis();

      size_t perturbation_count{1};
      while (perturbation_count <= number_of_perturbations_per_history)
      {
        if (perturbation_count % 100 == 0)
          std::cout << "\t -- " << perturbation_count
                    << " perturbations completed" << std::endl;

        // choose a random dead cell in current grid to make alive
        apply_perturbation();

        // each time we perturb the system, comparison with any recent history
        // becomes meaningless
        recent_history_.clear();
        record_history();

        // evolve again to stasis
        evolve_to_stasis();

        perturbation_count++;
      }
    }

    //==========================================================================
    // default number of histories is 1
    void run_histories_with_perturbations(
                            int number_of_perturbations_per_history,
                            size_t number_of_histories )
    {
      using namespace hdf5Settings;

      // print simulation information
      print_header();

      // --------------------
      // for timing estimates
      Stopwatch sw;

      // loop over desired number of histories to simulate
      max_histories = number_of_histories;
      for (int iHistory = 0; iHistory < max_histories; ++iHistory)
      {
        sw.Reset();
        sw.Start();
        std::cout << " - History " << iHistory << ":" << std::endl;

        // runs single history with given number of perturbations
        run_history_with_perturbations( number_of_perturbations_per_history );

        // output resulting evolution as dataset to HDF5 file
        output_history_to_HDF5(iHistory, OutputMode::Sequential);

        sw.Stop();
        std::cout << "finished in " << sw.PrintTime() << "s." << std::endl;
      }
    }

    //==========================================================================
    // output full grid history to dataset in HDF5 file
    void output_history_to_HDF5( size_t current_history,
                                 hdf5Settings::OutputMode mode );

    //==========================================================================
    // public functions to initialize HDF5 file and set HDF5 filename
    void set_HDF5_filename();
    void initialize_HDF5();

    //====
    // getters / setters
    inline void set_max_histories( size_t number_of_histories )
    {
      max_histories = number_of_histories;
    }

};

#include "CellularAutomaton.cpp"
#include "output.cpp"

#endif
