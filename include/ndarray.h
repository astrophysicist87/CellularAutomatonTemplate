#pragma once
#include <algorithm>
#include <iostream>
#include <iterator>
#include <numeric>
#include <vector>

namespace nd_array
{
  using std::vector, std::cout, std::endl;

  template <typename U>
  class NDarray
  {
    private:
      size_t D_{}, cD_;
      std::vector<size_t> dimensions_, weights_;
      vector<U> data_{};

      // template function to compute ND index in flat array data_
      template<typename T>
      inline size_t index(std::initializer_list<T> l) const
      {
        return std::inner_product(l.begin(), l.end(), weights_.begin(), 0);
      }

      // template to yield number of arguments supplied to constructor
      template<typename T, typename... Ts>
      constexpr size_t get_dimension(const T& arg0, const Ts&... args)
      {
        return 1 + get_dimension(args...);
      }

      // obligatory template specialization
      template<typename T>
      constexpr size_t get_dimension(const T& arg) { return 1; }

    //==========================================================================
    // public methods below
    public:
      // constructor: default
      NDarray(){}
      // constructor: NDarray<value_type> obj(dim1, dim2, ..., dimn)
      template<typename... Ts>
      NDarray(size_t arg0, Ts... args)
      : D_{ get_dimension(arg0, args...) }, // get dimension
        cD_{ 1+sizeof...(args) },           // alternate dimension
        dimensions_{ { arg0, args... } }    // vector containing all arguments
      {
        // compute total length of internal vector
        auto vol_ = std::reduce(dimensions_.cbegin(), dimensions_.cend(), 1, std::multiplies{});
        if ( vol_ == 0 )
        {
          std::cout << "NDarray ERROR: All NDarray dimensions must be non-zero." << std::endl;
          std::cerr << "NDarray ERROR: All NDarray dimensions must be non-zero." << std::endl;
          abort();
        }
        data_.resize(vol_);
        weights_.resize(D_);
        std::partial_sum(dimensions_.cbegin(), dimensions_.cend(),
                         weights_.begin(), std::multiplies());

        // weights_ vector needed to compute index efficiently
        std::transform(weights_.cbegin(), weights_.cend(),
                       weights_.begin(),
                       [&vol_](size_t w){ return vol_ / w; });
      }

      // delegator constructor required to work with array constructor
      template <size_t N, size_t... I>
      NDarray(const std::array<size_t, N>& args, std::index_sequence<I...>)
      : NDarray(args[I]...)
      {}

      // constructor which accepts array instead of explicit list
      template <size_t N>
      NDarray(const std::array<size_t, N>& args)
      : NDarray(args, std::make_index_sequence<N>{})
      {}

      // convenience functions
      auto get_size() { return data_.size(); }
      auto get_dimension() { return D_; }

      // return dimensions of array (useful for exporting to file)
      auto dimensions() const { return dimensions_; }

      // return current data stored in array (useful for exporting to file)
      auto data() const { return data_; }
      auto & data() { return data_; }

      // use this to overwrite data
      void overwrite_data(const vector<U> & data_in_)
      {
        if (data_.size() != data_in_.size())
        {
          std::cerr << "Error: attempt to overwrite with data of invalid size!" << endl
               << "data_.size() = " << data_.size() << endl
               << "data_in_.size() = " << data_in_.size() << endl;
          abort();
        }
        data_ = data_in_;
        return;
      }

      // return reference to array element
      template <typename T, typename... Ts>
      inline U& operator()(T arg0, Ts... args)
      {
        return data_[index<T>( { arg0, args... } )];
      }

      // return value stored in array element
      template <typename T, typename... Ts>
      inline U operator()(size_t arg0, Ts... args) const
      {
        return data_[index<T>( { arg0, args... } )];
      }

      // convenience function to get flattened index if needed
      template <typename T, typename... Ts>
      inline size_t get_index(T arg0, Ts... args) const
      {
        return index<T>( { arg0, args... } );
      }

      // // convenience function to check that indices are in bounds
      // template <typename T, typename... Ts>
      // inline bool is_in_bounds(T arg0, Ts... args) const
      // {
      //   return ???????;
      // }

  };

}
