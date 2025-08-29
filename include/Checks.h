#pragma once

namespace checks
{
  void check_boundary_conditions()
  {
    //--------------------------------------------------------------------------
    // BOUNDARY_CONDITIONS must be defined
    #ifndef BOUNDARY_CONDITIONS
      static_assert( false,
                     "\n\n*** Boundary-conditions type must be defined. ***\n"
                     "    Allowed options are:\n"
                     "      - Absorbing\n"
                     "      - Open\n"
                     "      - Periodic\n" );
    #endif
    //--------------------------------------------------------------------------
    static_assert( BOUNDARY_CONDITIONS == "Absorbing" ||
                   BOUNDARY_CONDITIONS == "Open"      ||
                   BOUNDARY_CONDITIONS == "Periodic",
                   "\n\n*** Boundary-conditions type is invalid. ***\n"
                   "    Allowed options are:\n"
                   "      - Absorbing\n"
                   "      - Open\n"
                   "      - Periodic\n" );
    return;
  }

  void check_simulation_mode()
  {
    //--------------------------------------------------------------------------
    // BOUNDARY_CONDITIONS must be defined
    #ifndef SIMULATION_MODE
      static_assert( false,
                     "\n\n*** Simulation mode must be defined. ***\n"
                     "    Allowed options are:\n"
                     "      - HISTORIES\n"
                     "      - PERTURBATIONS\n" );
    #endif
    //--------------------------------------------------------------------------
    static_assert( SIMULATION_MODE == "HISTORIES" ||
                   SIMULATION_MODE == "PERTURBATIONS",
                   "\n\n*** Simulation mode is invalid. ***\n"
                   "    Allowed options are:\n"
                   "      - HISTORIES\n"
                   "      - PERTURBATIONS\n" );
    //--------------------------------------------------------------------------
    if constexpr ( SIMULATION_MODE == "PERTURBATIONS" )
      static_assert( BOUNDARY_CONDITIONS == "Absorbing",
                     "\n\n*** Simulation mode = PERTURBATIONS requires "
                     "BOUNDARY_CONDITIONS == \"Absorbing\". ***\n" );
    return;
  }

  //============================================================================
  void compilation_settings()
  {
    check_boundary_conditions();
    check_simulation_mode();
  }
}
