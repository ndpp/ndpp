# Declarations of the C++ core (ndpp/core/*.hpp) for the Cython bindings.

from libcpp cimport bool


cdef extern from "common.hpp" namespace "ndpp" nogil:
    cdef int HISTOGRAM, LINLIN, LINLOG, LOGLIN, LOGLOG
    cdef int ADIST_TABULAR, ADIST_UNIFORM, ADIST_DISCRETE
    cdef int N_QUAD

    cdef struct Tabular:
        const double* x
        const double* p
        size_t n
        int interpolation

    cdef struct Tabulated1D:
        const double* x
        const double* y
        size_t n
        const long* breakpoints
        const long* interpolation
        size_t n_regions


cdef extern from "distributions.hpp" namespace "ndpp" nogil:
    cdef cppclass KalbachMann:
        Tabular edist
        Tabulated1D slope
        const double* precompound
        double Eout_min
        double Eout_max
        double eval(double mu, double Eout)

    cdef cppclass Uncorrelated:
        Tabular adist
        Tabular edist
        double Eout_min
        double Eout_max
        double eval(double mu, double Eout)
        void integrate_lab(const double* Eouts, int n_edges,
                           const double* angle, int n_angle, double* out)
        void angle_moments(const double* mus_grid, int n_grid,
                           const double* wgts, int n_moments,
                           double* moments)
        void angle_bins(const double* mus, int n_mus, double* bins)

    cdef cppclass Correlated:
        Tabular edist
        size_t n_adists
        size_t max_points
        const double* adists_x
        const double* adists_p
        const int* adists_type
        const int* adists_interp
        const int* adists_dim
        double Eout_min
        double Eout_max
        double eval(double mu, double Eout)
        void integrate_pieces(const double* Eouts, int n_edges,
                              const double* adist_values, int n_values,
                              double* out)
        void adist_moments(const double* mus_grid, int n_grid,
                           const double* wgts, int n_moments,
                           double* moments)
        void adist_bins(const double* mus, int n_mus, double* bins)

    cdef cppclass NBody:
        double Emax
        double Estar
        double C
        double exponent
        double Eout_min
        double Eout_max
        double eval(double mu, double Eout)
        void integrate_lab(const double* Eouts, int n_edges,
                           const double* mus, int n_mus, int n_values,
                           double* out, double* grid)


cdef extern from "energyangle.hpp" namespace "ndpp" nogil:
    void integrate_cm_legendre[D](const D& d, double Ein, const double* Eouts,
                                  int n_edges, double awr, int order,
                                  double* out, double* y)
    void integrate_cm_histogram[D](const D& d, double Ein,
                                   const double* Eouts, int n_edges,
                                   double awr, const double* mus, int n_mus,
                                   double* out, double* y)


cdef extern from "twobody_tar.hpp" namespace "ndpp" nogil:
    cdef cppclass TwoBodyTAR:
        Tabular adist
        double awr
        double R
        double to_lab(double w)
        void integrate_legendre(double Ein, const double* Eouts, int n_edges,
                                int order, double* out)
        void integrate_histogram(double Ein, const double* Eouts, int n_edges,
                                 const double* mus, int n_mus, double* out,
                                 double* points)
        @staticmethod
        int max_points(int n_mus)


cdef extern from "freegas.hpp" namespace "ndpp" nogil:
    cdef cppclass FreeGasKernel:
        Tabular adist
        Tabulated1D xs
        bool constant_xs
        double beta
        double half_beta_2
        double alpha
        double awr
        double kT
        void er_integral(const double* mus, int n_mu, double Eout, double Ein,
                         double* results)

    cdef cppclass TwoBodyFGK:
        FreeGasKernel kernel
        double Ein
        double Eout_min
        double Eout_max
        int set_range(double Eout_first, double Eout_last)
        void integrate_legendre(const double* Eouts, int n_edges, int order,
                                const double* mus_grid, int n_grid,
                                const double* wgts, double* out, double* fmu,
                                double* grid)
        void integrate_histogram(const double* Eouts, int n_edges,
                                 const double* mus, int n_mus, double* out,
                                 double* grid)


cdef extern from "freegas_sab.hpp" namespace "ndpp::freegas_sab" nogil:
    cdef int MAX_MOMENTS

    cdef struct Kernel:
        double Ein
        double awr
        double kT
        int n_moments
        const double* mus
        int n_cm
        bool cm_histogram
        const double* cm_mu
        const double* cm_pdf

    void integrate_groups(const Kernel& k, const double* Eouts, int n_edges,
                          double tolerance, double* out)
