#ifndef INTERFACE_TO_HDF5_H
#define INTERFACE_TO_HDF5_H

#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <variant>
#include <vector>

#include "H5Cpp.h"

#ifndef H5_NO_NAMESPACE
  using namespace H5;
#endif

using std::string;
using std::vector;

//---------------------------------------------------------------------------
// convenient way to get string with zeros padded at beginning
namespace string_converter
{
  template< typename T,
            typename = typename std::enable_if_t< std::is_integral_v<T> > >
  string get_zero_padded( T x, int width )
  {
    std::ostringstream ss;
    ss << std::setw( width ) << std::setfill( '0' ) << x;
    return ss.str();
  }
}

//------------------------------------------------------------------------------
// convenient struct for passing datasets to be exported to HDF5
template<typename T>
struct HDF5_dataset
{
  std::vector<T> v{};
  std::vector<size_t> dimensions{};
  std::string name{};
};

using HDF5_dataset_var = std::variant<HDF5_dataset<int>,
                                      HDF5_dataset<size_t>,
                                      HDF5_dataset<double>>;

// see if name exists in existing file
// https://support.hdfgroup.org/documentation/hdf5/latest/class_h5_1_1_h5_location.html#a4675ca8d4a4138820836fae7577e8b91

//---------------------------------------------------------------------------
class interface_to_HDF5
{

  private:
    H5std_string FILE_NAME;
    string GROUPEVENT_NAME = "/Events";

  public:

    interface_to_HDF5(){}

    //--------------------------------------------------------------------------
    void output_int_attribute(Group & group, int value, string name)
    {
      hsize_t dims[1]; dims[0] = 1;
      DataSpace dspace(1, dims);
      Attribute att = group.createAttribute(name.c_str(), PredType::NATIVE_INT, dspace );
      att.write(PredType::NATIVE_INT, &value);

      return;
    }

    //--------------------------------------------------------------------------
    void set_filename( const std::string & filename ) { FILE_NAME = filename; }

    //--------------------------------------------------------------------------
    void initialize( const std::string & filename,
                     const vector<int> & parameters,
                     const vector<string> & parameter_names )
    {
      try
      {
        Exception::dontPrint();

        // create the file
        set_filename( filename );
        auto file = std::make_unique<H5File>( FILE_NAME, H5F_ACC_TRUNC );

        // create a group
        Group groupEvent(file->createGroup(GROUPEVENT_NAME.c_str()));

        // output event-level attributes (e.g., rule used)
        for (int i = 0; i < parameters.size(); i++)
          output_int_attribute( groupEvent, parameters[i], parameter_names[i] );
      }

      // catch any errors
      catch( FileIException error )      { error.printErrorStack(); abort(); }
      catch( DataSetIException error )   { error.printErrorStack(); abort(); }
      catch( DataSpaceIException error ) { error.printErrorStack(); abort(); }

      return;
    }

    //--------------------------------------------------------------------------
    // Determine the appropriate HDF5 datatype for given fundamental type
  	template <typename T>
  	const auto get_HDF5_Type( const vector<T> & v )
  	{
  		if constexpr ( std::is_same_v<T, int> )
  			return PredType::NATIVE_INT;
  		else if constexpr ( std::is_same_v<T, size_t> )
  			return PredType::NATIVE_HSIZE;
  		else if constexpr ( std::is_same_v<T, double> )
  			return PredType::NATIVE_DOUBLE;
  		else
  		{
  			std::cerr << __PRETTY_FUNCTION__
                  << " Unexpected type entered!" << std::endl;
  			std::abort();
  		}
  		std::cerr << "Shouldn't have gotten here!" << std::endl;
  		std::abort();
  	}

    //--------------------------------------------------------------------------
    // generic function to export any given dataset
    template<typename T>
    void export_dataset_core( const HDF5_dataset<T> & dataset_to_export,
                              const string & frame_name )
    {
      auto file = std::make_unique<H5File>( FILE_NAME, H5F_ACC_RDWR );

      string FRAME_NAME = GROUPEVENT_NAME + "/" + frame_name;
      Group groupFrame = (file->exists(FRAME_NAME.c_str())) ?
                          file->openGroup(FRAME_NAME.c_str()) :
                          file->createGroup(FRAME_NAME.c_str());

      const size_t D = dataset_to_export.dimensions.size();
      hsize_t dims[D];
      for (size_t i = 0; i < D; ++i)
        dims[i] = dataset_to_export.dimensions[i];
      DataSpace dataspace(D, dims);

      auto datatype = get_HDF5_Type( dataset_to_export.v );

      string DATASET_NAME = dataset_to_export.name;
      DataSet dataset = groupFrame.createDataSet(
                            DATASET_NAME.c_str(), datatype, dataspace);

      dataset.write(dataset_to_export.v.data(), datatype);
    }

    void export_dataset( const HDF5_dataset_var & dataset_to_export,
                         const string & frame_name )
    {
      if (std::holds_alternative<HDF5_dataset<int>>(dataset_to_export))
        export_dataset_core( std::get<HDF5_dataset<int>>( dataset_to_export),
                                                          frame_name );
      else if (std::holds_alternative<HDF5_dataset<size_t>>(dataset_to_export))
        export_dataset_core( std::get<HDF5_dataset<size_t>>(dataset_to_export),
                                                            frame_name );
      else if (std::holds_alternative<HDF5_dataset<double>>(dataset_to_export))
        export_dataset_core( std::get<HDF5_dataset<double>>(dataset_to_export),
                                                            frame_name );
      else
      {
        std::cout << "Invalid HDF5 dataset type!" << std::endl;
        std::abort();
      }
    }

    //--------------------------------------------------------------------------
    // this is the function which manages export of all datasets to HDF file
    void output_history( const vector<HDF5_dataset_var> & datasets_to_export,
                        const string & frame_name )
    {
      // loop over vector of datasets, export each one
      for ( const auto & dataset_to_export : datasets_to_export )
        export_dataset( dataset_to_export, frame_name );
    }

};

#endif
