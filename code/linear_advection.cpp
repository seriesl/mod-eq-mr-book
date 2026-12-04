// Copyright 2018-2025 the samurai's authors
// SPDX-License-Identifier:  BSD-3-Clause

// 1D linear advection  u_t + V u_x = 0  on a periodic domain, solved with
// one-step OS schemes (order 1..3) on an adaptive multiresolution mesh (samurai).
//
// Section 6.1 of "Error analyses of Finite Volume schemes on adaptive meshes for
// convection PDEs through the combination of multiresolution analysis and modified
// equation theory" (2026):  u0(x) = cos(pi x / 2)^10 on [-1, 1], V = 1, T = 2, C = 0.5.
//
// Main options (samurai options included):
//   --order N              scheme order: 1 upwind, 2 Lax-Wendroff, 3 OS-3
//   --min-level / --max-level
//   --mr-eps EPS, --mr-reg R
//   --finer-level-flux F   0: direct evaluation (s_hat = 0), -1: fluxes at max level (s_hat = s = 1)
//   --Tf, --cfl, --velocity, --left, --right
//   --path, --filename     output directory and file name prefix
//   --nfiles N             1: final solution only, <filename>.h5 (default)
//                          0: solution at every time step
//                          N > 1: solution at t_k = k Tf / N, k = 0..N, <filename>_level_<min>_<max>_ite_<k>.h5
//                          The time t is stored in each file (HDF5 attribute "time", <Time> node of the XDMF).
//
// The time step is global and fixed: dt = Tf / n_steps with n_steps the smallest integer such that
// dt <= cfl * dx_finest / V (dt = cfl * dx_finest / V when Tf is a multiple of it).

#include <samurai/io/hdf5.hpp>
#include <samurai/mr/adapt.hpp>
#include <samurai/mr/mesh.hpp>
#include <samurai/samurai.hpp>

#include <cmath>
#include <filesystem>
#include <numbers>

namespace fs = std::filesystem;

#include "convection_lin_os.hpp"

struct Params
{
    double left_box      = -1.;
    double right_box     = 1.;
    double velocity      = 1.;
    double Tf            = 2.;
    double cfl           = 0.5;
    std::size_t order    = 1;
    std::size_t nfiles   = 1;
    fs::path path        = fs::current_path();
    std::string filename = "linear_advection";
};

// Initial condition of the paper (2-periodic)
inline double u0(double x)
{
    return std::pow(std::cos(0.5 * std::numbers::pi * x), 10);
}

// Save the solution, the level of the cells and the time t in samurai h5/xdmf format (as in burgers_os_ls.cpp)
template <class Field>
void save(const fs::path& path, const std::string& filename, const double t, const Field& u, const std::string& suffix = "")
{
    auto mesh   = u.mesh();
    auto level_ = samurai::make_scalar_field<std::size_t>("level", mesh);

    if (!fs::exists(path))
    {
        fs::create_directories(path);
    }

    samurai::for_each_cell(mesh,
                           [&](const auto& cell)
                           {
                               level_[cell] = cell.level;
                           });

    samurai::Hdf5Options<std::decay_t<decltype(mesh)>> options;
    options.metadata = [&](samurai::MetadataWriter& writer)
    {
        writer.time(t); // HDF5 attribute "time" + <Time> node in the XDMF
    };
    samurai::save(path, fmt::format("{}{}", filename, suffix), options, mesh, u, level_);
}

template <std::size_t order>
int run(const Params& p)
{
    constexpr std::size_t dim = 1;

    const samurai::Box<double, dim> box({p.left_box}, {p.right_box});

    // default levels (overridden by --min-level / --max-level)
    auto config = samurai::mesh_config<dim>()
                      .min_level(3)
                      .max_level(7)
                      .periodic(true)
                      .max_stencil_radius(2); 
    auto mesh = samurai::mra::make_mesh(box, config);

    const std::size_t min_level = mesh.min_level();
    const std::size_t max_level = mesh.max_level();

    auto u    = samurai::make_scalar_field<double>("u", mesh);
    auto unp1 = samurai::make_scalar_field<double>("unp1", mesh);

    // Initial solution
    samurai::for_each_cell(mesh,
                           [&](auto& cell)
                           {
                               u[cell] = u0(cell.center(0));
                           });

    // default MR parameters (overridden by --mr-eps / --mr-reg)
    auto MRadaptation = samurai::make_MRAdapt(u);
    auto mra_config   = samurai::mra_config().epsilon(1e-3).regularity(1.);
    // Initial mesh: the field is set on the uniform mesh at the finest level (start level of the mesh),
    // then a single adaptation encodes and thresholds it (coarse leaves: mean of the children)
    MRadaptation(mra_config);

    // Global fixed time step dictated by the finest level, adjusted so that Tf is reached exactly
    const double dx           = mesh.cell_length(max_level);
    const double dt_cfl       = p.cfl * dx / p.velocity;
    const std::size_t n_steps = static_cast<std::size_t>(std::ceil(p.Tf / dt_cfl - 1e-10));
    double dt                 = p.Tf / static_cast<double>(n_steps);

    // Convection operator: linear one-step fluxes (convection_lin_os.hpp)
    samurai::VelocityVector<dim> velocity = {p.velocity};
    auto conv                             = samurai::make_convection_os<decltype(u), order>(dt, velocity);

    const int flf = conv.finer_level_flux();
    std::cout << "Linear advection 1D: order " << order << ", levels [" << min_level << ", " << max_level << "]"
              << ", eps = " << mra_config.epsilon() << ", reg = " << mra_config.regularity() << ", finer-level-flux = " << flf
              << ", C = " << p.velocity * dt / dx << ", n_steps = " << n_steps << std::endl;

    // Output
    const double dt_save = p.nfiles == 0 ? dt : p.Tf / static_cast<double>(p.nfiles);
    double t_save        = p.nfiles == 1 ? p.Tf : dt_save; // next output time
    std::size_t nsave    = 0;
    auto suffix          = [&]()
    {
        return p.nfiles != 1 ? fmt::format("_level_{}_{}_ite_{}", min_level, max_level, nsave) : std::string();
    };

    if (p.nfiles != 1)
    {
        save(p.path, p.filename, 0.0, u, suffix());
        nsave++;
    }

    //   Time iteration
    for (std::size_t n = 0; n < n_steps; ++n)
    {
        // Mesh adaptation (refinement with Harten heuristics + coarsening)
        MRadaptation(mra_config);
        samurai::update_ghost_mr(u);

        unp1.resize();
        unp1 = u - dt * conv(u);
        samurai::swap(u, unp1);

        // Save the result
        const double t = static_cast<double>(n + 1) * dt;
        std::cout << fmt::format("iteration {}: t = {:.12f}, dt = {}", n + 1, t, dt) << std::flush;
        if (t >= t_save - 1e-10 * dt || n + 1 == n_steps)
        {
            std::cout << "  (saving results)" << std::flush;
            save(p.path, p.filename, t, u, suffix());
            nsave++;
            t_save += dt_save;
        }
        std::cout << std::endl;
    }

    return 0;
}

int main(int argc, char* argv[])
{
    auto& app = samurai::initialize("1D linear advection with OS schemes on adaptive MR meshes", argc, argv);

    Params p;
    app.add_option("--left", p.left_box, "The left border of the box")->capture_default_str()->group("Simulation parameters");
    app.add_option("--right", p.right_box, "The right border of the box")->capture_default_str()->group("Simulation parameters");
    app.add_option("--velocity", p.velocity, "The velocity V > 0 of the advection equation")
        ->capture_default_str()
        ->group("Simulation parameters");
    app.add_option("--cfl", p.cfl, "The Courant number C = V dt / dx (finest level)")->capture_default_str()->group("Simulation parameters");
    app.add_option("--Tf", p.Tf, "Final time")->capture_default_str()->group("Simulation parameters");
    app.add_option("--order", p.order, "Order of the OS scheme (1: upwind, 2: Lax-Wendroff, 3: OS-3)")
        ->capture_default_str()
        ->check(CLI::Range(1, 3))
        ->group("Simulation parameters");
    app.add_option("--path", p.path, "Output path")->capture_default_str()->group("Output");
    app.add_option("--filename", p.filename, "Output file name (without extension)")->capture_default_str()->group("Output");
    app.add_option("--nfiles", p.nfiles, "Number of output files (1: final time only, 0: every time step)")->capture_default_str()->group("Output");

    SAMURAI_PARSE(argc, argv);

    if (p.velocity <= 0)
    {
        std::cerr << "Only V > 0 is supported" << std::endl;
        return 1;
    }

    int ret = 0;
    switch (p.order)
    {
        case 1: ret = run<1>(p); break;
        case 2: ret = run<2>(p); break;
        case 3: ret = run<3>(p); break;
        default: std::cerr << "Unsupported order " << p.order << std::endl; ret = 1;
    }

    samurai::finalize();
    return ret;
}
