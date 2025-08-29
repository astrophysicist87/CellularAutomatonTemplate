#pragma once
#include <array>
#include <cmath>
#include <iostream>
#include <random>
#include <utility>
#include <vector>

#include "ndarray.h"

// define new type for convenience
template<size_t N>
using padded_dimensions
        = std::pair< std::array<size_t, N>, size_t >;

template<size_t N>
class GridGenerator
{
  private:

    int seed{-1};

    size_t buffer_{0};

    std::array<size_t, N> dimensions_;

    nd_array::NDarray<int> grid_;

    // Set up random number generation
    std::random_device rnd_device;
    std::mt19937 rng;
    std::uniform_int_distribution<int>
      dist{ std::uniform_int_distribution<int>(0,1) };

    // // initialize with single point at (or near) center
    // NDarray_initial_grid_2D( (size_big-1)/2, (size_big-1)/2 ) = 1;
    //
    // // initialize with blinker (initially vertical)
    // NDarray_initial_grid_2D( (size_big-1)/2, (size_big-1)/2 ) = 1;
    // NDarray_initial_grid_2D( (size_big-1)/2, (size_big+1)/2 ) = 1;
    // NDarray_initial_grid_2D( (size_big-1)/2, (size_big-3)/2 ) = 1;
    //
    // // initialize with glider
    // NDarray_initial_grid_2D( (size_big-1)/2, (size_big-1)/2 ) = 1;
    // NDarray_initial_grid_2D( (size_big-1)/2, (size_big+1)/2 ) = 1;
    // NDarray_initial_grid_2D( (size_big-1)/2, (size_big-3)/2 ) = 1;
    // NDarray_initial_grid_2D( (size_big-3)/2, (size_big-3)/2 ) = 1;
    // NDarray_initial_grid_2D( (size_big-5)/2, (size_big-1)/2 ) = 1;

  public:

    // GridGenerator( std::array<size_t,N> dimensions, int seed_in = -1 )
    GridGenerator( const padded_dimensions<N> & input, int seed_in = -1 )
    : dimensions_{input.first},
      buffer_{input.second},
      seed{seed_in}
    {
      // check validity of dimensions
      if constexpr (N > 2)
      {
        std::cout << "Grid with dimension D = " << N << " is not supported!"
                  << std::endl;
        std::abort();
      }

      // set random number generator
      rng = ( seed < 0 ) ?
            std::mt19937( rnd_device() ) :
            std::mt19937( seed );

      // add enough space to the grid for the buffer and create expanded grid
      for (auto & dim : dimensions_) dim += 2*buffer_;
      grid_ = nd_array::NDarray<int>( dimensions_ );
    }

    // generate a random grid (returned by copy)
    nd_array::NDarray<int> random_grid()
    {
      auto gen = [&]() { return dist(rng); };
      std::generate(grid_.data().begin(), grid_.data().end(), gen);

      // buffer cells should be empty, so erase them
      // (this is slightly inefficient since the rng is being called for cells
      //  that must be erased anyway, but it is an easy fix if this block turns
      //  out to be a bottleneck, which seems unlikely)
      if (buffer_ > 0)
      {
        if constexpr (N == 1)
        {
          // use branchless computing to zero buffer cells (1D)
          size_t size = dimensions_[0];
          for (size_t ix = 0; ix < size; ++ix)
            grid_(ix) *= static_cast<int>( ix >= buffer_       &&
                                           ix < size - buffer_ );
        }
        else
        {
          // use branchless computing to zero buffer cells (2D)
          size_t xsize = dimensions_[0];
          size_t ysize = dimensions_[1];
          for (size_t ix = 0; ix < xsize; ++ix)
          for (size_t iy = 0; iy < ysize; ++iy)
            grid_(ix,iy) *= static_cast<int>( ix >= buffer_        &&
                                              ix < xsize - buffer_ &&
                                              iy >= buffer_        &&
                                              iy < ysize - buffer_ );
        }
      }

      return grid_;
    }

};
