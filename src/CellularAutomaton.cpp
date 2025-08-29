#ifndef CELLULARAUTOMATON_CPP
#define CELLULARAUTOMATON_CPP
#include "CellularAutomaton.h"

//==============================================================================
#ifdef TRACK_ACTIVITY
// function to compute activity (total number of births / deaths between two
// consecutive timesteps)
template<size_t N>
size_t CellularAutomaton<N>::activity( const auto & grid1,
                                       const auto & grid2 )
{
  size_t activity{};
  size_t size = grid1.size();

  // tally all cells which changed (from dead to alive or vice versa)
  for (size_t i = 0; i < size; ++i)
    activity += static_cast<size_t>( grid1[i] != grid2[i] );

  return activity;
}
#endif
//==============================================================================


//==============================================================================
#ifdef TRACK_ACTIVE_SITE_CORRELATIONS
template<size_t N>
auto CellularAutomaton<N>::compute_correlations()
{
  using std::min;
  auto grid_dims = grid_.dimensions();
  std::vector<size_t> correlations{};
  if constexpr (N == 1)
  {
    std::cout << "WARNING: NEED TO VALIDATE THIS BRANCH BEFORE USING!!!" << std::endl;
    if (true)
    {
      std::cout << "Aborting." << std::endl;
      std::abort();
    }
    else
    {
      std::cout << "Returning empty correlation function." << std::endl;
      return std::vector<size_t>{};
    }
    // if dimension is even, lower limit is closer (and therefore gives max r)
    size_t xsize = grid_dims[0];
    size_t x_center = (xsize-1)/2;

    // lambda to get distance between two cells
    auto d = [] (size_t x0, size_t x1)
             { return std::abs(static_cast<long long int>(x1 - x0)); };

    // choose only sites which are alive
    std::vector<size_t> living_cells;
    living_cells.reserve(grid_.data().size());
    for (size_t index = 0; const auto & cell: grid_.data())
    {
      if (cell == 1) living_cells.push_back(index);
      index++;
    }

    // the rest of the algorithm makes no sense if there are no living cells!
    if (living_cells.empty())
      return correlations;

    // choose alive site closest to center
    auto index_of_minimum = *std::min_element(
                            living_cells.cbegin(), living_cells.cend(),
                            [x_center, d] (auto x1, auto x2)
                            { return d(x1,x_center) < d(x2,x_center); } );

    // max radius is shortest distance to an edge
    size_t max_r = std::min( d(0,index_of_minimum),
                             d(xsize-1,index_of_minimum) );

    // vector to hold the active site counts at each r bin
    // (+1 to hold d == max_r tally)
    correlations.resize( max_r + 1 );

    // compute correlations in a "branchless" way
    for (size_t ix = 0; ix < xsize; ++ix)
    {
      // cell's distance from "center"
      auto distance = d( index_of_minimum, ix );

      // check if r distance of this cell from "center" is always within grid
      auto include_cell{ static_cast<size_t>( distance <= max_r ) };

      // choose which bin to update and then update it
      // note that, if the max_r ever goes out of the grid, the updated bin is
      // the r == 0 one, but it is also updated by zero as well (so we never
      // count a cell at a distance which goes out of range)
      size_t r_bin_to_update = include_cell * distance;
      correlations.at( r_bin_to_update ) += include_cell;
    }
  }
  else
  {
    // if dimension is even, lower limit is closer (and therefore gives max r)
    size_t xsize = grid_dims[0];
    size_t ysize = grid_dims[1];
    size_t x_center = (xsize-1)/2;
    size_t y_center = (ysize-1)/2;

    // check that grid dimensions are either both even or both odd
    if ((xsize + ysize)%2 == 1)
    {
      std::cout << "Invalid dimensions!" << std::endl;
      std::cout << "xsize = " << xsize << std::endl;
      std::cout << "ysize = " << ysize << std::endl;
      std::cout << "Not computing correlations" << std::endl;
      return correlations;
    }

    // define some lambdas for convenience below
    // distance between two cells (use double type to get accurate distances)
    auto d_basic = [] (size_t x0, size_t y0, size_t x1, size_t y1)
             {
               return sqrt( static_cast<double>(  (x1-x0)*(x1-x0)
                                                + (y1-y0)*(y1-y0) ) );
             };
    // distance to unique center of odd-sized grid
    auto d_cen_odd = [x_center, y_center, d_basic] (auto x, auto y)
                     {
                       return d_basic(x_center, y_center, x, y);
                     };
    // distance to non-unique center of even-sized grid
    auto d_cen_even = [x_center, y_center, d_basic] (auto x, auto y)
                      {
                        return std::min({
                                      d_basic(x_center,   y_center,   x, y),
                                      d_basic(x_center+1, y_center,   x, y),
                                      d_basic(x_center,   y_center+1, x, y),
                                      d_basic(x_center+1, y_center+1, x, y) });
                      };
    // whatever distance function is appropriate for this grid
    // auto d_cen = ( xsize % 2 == 0 ) ? d_cen_even : d_cen_odd;
    auto d_cen = [xsize, d_cen_odd, d_cen_even] (auto x, auto y)
                 {
                   if (xsize%2==0)
                     return d_cen_even(x, y);
                   else
                     return d_cen_odd(x, y);
                 };


    // choose only sites which are alive
    std::vector<std::vector<size_t>> living_cells;
    // living_cells.reserve(xsize * ysize);
    for (size_t ix = 0; ix < xsize; ++ix)
    for (size_t iy = 0; iy < ysize; ++iy)
      if (grid_(ix, iy) == 1)
        living_cells.push_back({ix, iy});

    //==========================================================================
    // PRINT FOR DEBUG
    // std::cout << "\n\t";
    // for (size_t iy = 0; iy < ysize; ++iy)
    // {
    //   for (size_t ix = 0; ix < xsize; ++ix)
    //   {
    //     std::string c = "O";
    //     if ( grid_(ix, iy) == 1 )
    //       c = std::to_string( static_cast<size_t>( d_cen(ix, iy) ) );
    //     std::cout << c << " ";
    //   }
    //   std::cout << "\n\t";
    // }
    // std::cout << std::endl << std::endl;
    //==========================================================================


    // the rest of the algorithm makes no sense if there are no living cells!
    if (living_cells.empty())
      return correlations;


    // choose alive site closest to center
    auto minimum = *std::min_element(
                    living_cells.cbegin(), living_cells.cend(),
                    [d_cen] (auto p1, auto p2)
                    { return d_cen(p1[0], p1[1]) < d_cen(p2[0], p2[1]); } );


    // max radius is shortest distance to an edge
    auto min_x = minimum[0];
    auto min_y = minimum[1];
    size_t max_r = static_cast<size_t>( std::min( { d_basic(0,       min_y,   min_x, min_y),
                               d_basic(xsize-1, min_y,   min_x, min_y),
                               d_basic(min_x,   0,       min_x, min_y),
                               d_basic(min_x,   ysize-1, min_x, min_y) } ) );

    //==========================================================================
    // PRINT FOR DEBUG
    // std::cout << "\n\t";
    // for (size_t iy = 0; iy < ysize; ++iy)
    // {
    //   for (size_t ix = 0; ix < xsize; ++ix)
    //   {
    //     char c = 'O';
    //     if ( ix == min_x && iy == min_y )
    //       c = '+';
    //     else if ( grid_(ix, iy) == 1 )
    //       c = 'X';
    //     std::cout << c << " ";
    //   }
    //   std::cout << "\n\t";
    // }
    // std::cout << std::endl << std::endl;
    //==========================================================================

    // vector to hold the active site counts at each r bin
    // (+1 to hold d == max_r tally)
    correlations.resize( max_r + 1 );

    // compute correlations in a "branchless" way
    for (size_t ix = 0; ix < xsize; ++ix)
    for (size_t iy = 0; iy < ysize; ++iy)
    {
      // cell's distance from "center"
      auto distance = static_cast<size_t>( d_basic( min_x, min_y, ix, iy ) );

      // check if r distance of this cell from "center" is always within grid
      auto include_cell{ static_cast<size_t>( distance <= max_r ) };

      // choose which bin to update and then update it
      // note that, if the max_r ever goes out of the grid, the updated bin is
      // the r == 0 one, but it is also updated by zero as well (so we never
      // count a cell at a distance which goes out of range)
      size_t r_bin_to_update = include_cell * distance;
      correlations.at( r_bin_to_update ) += include_cell * grid_(ix, iy);
    }
  }

  return correlations;
}
#endif
//==============================================================================


//==========================================================================
// function to update a 1D grid by one generation
template<size_t N>
void CellularAutomaton<N>::update_grid_1D()
{
  //----------------------------------------------------------------------------
  #ifdef TRACK_ENTROPY
  // total goes here
  double sum{0.0};

  constexpr int neighborhood_size = 3;
  auto entropy = get_entropy_array<neighborhood_size>();
  #endif
  //----------------------------------------------------------------------------

  std::vector<int> next_grid = grid_.data();
  size_t size = grid_.get_size();
  for (size_t index = 0; index < size; ++index)
  {
    int left_neighbor, current_cell, right_neighbor;
    //--------------------------------------------------------------------------
    // absorbing / open boundary conditions
    if constexpr ( BOUNDARY_CONDITIONS == "Absorbing" ||
                   BOUNDARY_CONDITIONS == "Open" )
    {
      int not_left_side  = static_cast<int>(index > 0);
      int not_right_side = static_cast<int>(index < size - 1);

      // set indices using periodic boundary conditions only to ensure
      // that grid is never out-of-bounds
      left_neighbor  = not_left_side * grid_((index - 1 + size) % size);
      current_cell   = grid_(index);
      right_neighbor = not_right_side * grid_((index + 1) % size);
    }
    //--------------------------------------------------------------------------
    // periodic boundary conditions by default
    else
    {
      left_neighbor  = grid_((index - 1 + size) % size);
      current_cell   = grid_(index);
      right_neighbor = grid_((index + 1) % size);
    }

    // Convert the neighborhood to a binary representation (e.g., 111, 110, etc.)
    int neighborhood_value = (left_neighbor << 2) | (current_cell << 1) | right_neighbor;

    // Apply the rule (represented as an integer) to determine the new state
    next_grid[index] = (rule_ >> neighborhood_value) & 1;

    //--------------------------------------------------------------------------
    // only do this if we're tracking entropy at each timestep
    #ifdef TRACK_ENTROPY
    sum -= entropy.at( left_neighbor + current_cell + right_neighbor );
    #endif
    //--------------------------------------------------------------------------
  }

  //----------------------------------------------------------------------------
  // update activity (need to know both current grid and new grid)
  #ifdef TRACK_ACTIVITY
  cumulative_activity_ += activity( grid_.data(), next_grid );
  #endif
  //----------------------------------------------------------------------------

  // update grid
  grid_.overwrite_data( next_grid );

  //----------------------------------------------------------------------------
  // only do this if we're tracking entropy at each timestep
  #ifdef TRACK_ENTROPY
  current_integrated_local_entropy = sum / size;
  #endif
  //----------------------------------------------------------------------------
}


//==========================================================================
// function to update a 2D grid by one generation
template<size_t N>
void CellularAutomaton<N>::update_grid_2D()
{
  //----------------------------------------------------------------------------
  #ifdef TRACK_ENTROPY
  // total goes here
  double sum{0.0};

  constexpr int neighborhood_size = 9;
  auto entropy = get_entropy_array<neighborhood_size>();
  #endif
  //----------------------------------------------------------------------------

  std::vector<int> next_grid = grid_.data();
  std::vector<size_t> dims = grid_.dimensions();
  size_t xsize = dims[0];
  size_t ysize = dims[1];
  for (size_t ix = 0; ix < xsize; ++ix)
  for (size_t iy = 0; iy < ysize; ++iy)
  {
    // set indices using periodic boundary conditions by default
    // and / or to ensure that grid is never out-of-bounds
    size_t left_index  = (ix - 1 + xsize) % xsize;
    size_t right_index = (ix + 1) % xsize;
    size_t upper_index = (iy - 1 + ysize) % ysize;
    size_t lower_index = (iy + 1) % ysize;

    int upperleft, upper, upperright,
        left, center, right,
        lowerleft, lower , lowerright;

    //--------------------------------------------------------------------------
    // absorbing / open boundary conditions
    if constexpr ( BOUNDARY_CONDITIONS == "Absorbing" ||
                   BOUNDARY_CONDITIONS == "Open" )
    {
      int not_left   = static_cast<int>(ix > 0);
      int not_right  = static_cast<int>(ix < xsize - 1);
      int not_top    = static_cast<int>(iy > 0);
      int not_bottom = static_cast<int>(iy < ysize - 1);

      // identify cell values
      upperleft  = not_top * not_left     * grid_(left_index,  upper_index);
      upper      = not_top                * grid_(ix,          upper_index);
      upperright = not_top * not_right    * grid_(right_index, upper_index);
      left       = not_left               * grid_(left_index,  iy);
      center     =                          grid_(ix,          iy);
      right      = not_right              * grid_(right_index, iy);
      lowerleft  = not_bottom * not_left  * grid_(left_index,  lower_index);
      lower      = not_bottom             * grid_(ix,          lower_index);
      lowerright = not_bottom * not_right * grid_(right_index, lower_index);
    }
    //--------------------------------------------------------------------------
    // periodic boundary conditions by default
    else
    {
      // identify cell values
      upperleft   = grid_(left_index,  upper_index);
      upper       = grid_(ix,          upper_index);
      upperright  = grid_(right_index, upper_index);
      left        = grid_(left_index,  iy         );
      center      = grid_(ix,          iy         );
      right       = grid_(right_index, iy         );
      lowerleft   = grid_(left_index,  lower_index);
      lower       = grid_(ix,          lower_index);
      lowerright  = grid_(right_index, lower_index);
    }

    // // Convert the neighborhood to a binary representation (e.g., 111, 110, etc.)
    // int neighborhood_value
    //       = (upperleft << 8) | (upper << 7)  | (upperright << 6) |
    //         (left << 5)      | (center << 4) | (right << 3)      |
    //         (lowerleft << 2) | (lower << 1)  | lowerright;

    // Assume totalistic rule on neighbors, excluding center
    int neighbor_sum = (( upperleft + upper + upperright
                        +      left         +      right
                        + lowerleft + lower + lowerright ) << 1) + center;

    // Apply the rule (represented as an integer) to determine the new state
    next_grid[grid_.get_index(ix, iy)] = (rule_ >> neighbor_sum) & 1;

    //--------------------------------------------------------------------------
    // only do this if we're tracking entropy at each timestep
    #ifdef TRACK_ENTROPY
    sum -= entropy.at(  upperleft +  upper + upperright
                      +      left + center +      right
                      + lowerleft +  lower + lowerright );
    #endif
    //--------------------------------------------------------------------------
  }

  //----------------------------------------------------------------------------
  // update activity (need to know both current grid and new grid)
  #ifdef TRACK_ACTIVITY
  cumulative_activity_ += activity( grid_.data(), next_grid );
  #endif
  //----------------------------------------------------------------------------

  // update grid
  grid_.overwrite_data( next_grid );

  //----------------------------------------------------------------------------
  // only do this if we're tracking entropy at each timestep
  #ifdef TRACK_ENTROPY
  current_integrated_local_entropy = sum / (xsize * ysize);
  #endif
  //----------------------------------------------------------------------------
}

#endif
