#pragma once
#include <samurai/schemes/fv.hpp>

#include <stdexcept>

namespace samurai
{
    /**
     * One-step (Lax-Wendroff type) schemes of order 1..3 for the linear
     * advection equation  u_t + V u_x = 0,  V > 0.
     *
     * The numerical flux at the interface j+1/2 (between stencil cells u[j] and u[j+1]) is
     *
     *   F = V * ( u_j + c2 (u_j - u_{j+1}) + c3 (u_{j-1} - 2u_j + u_{j+1}) )
     *
     * with nu = V dt / dx and
     *   c2 = (nu-1)/2,  c3 = (nu-1)(nu+1)/6.
     *
     *   order 1 : upwind                phi_{-1} = 1
     *   order 2 : Lax-Wendroff          phi_{-1} = (1+C)/2, phi_0 = (1-C)/2
     *   order 3 : OS-3                  phi_{-2} = -(1-C^2)/6,
     *                                   phi_{-1} = 1 - (1-C)/2 + (1-C^2)/3,
     *                                   phi_0    = (1-C)/2 - (1-C^2)/6
     * (notations of the paper, Section 2.4).
     *
     * These are the fluxes of Daru & Tenaud (JCP 2004), eqs. (3), (5)-(8), written in the form
     * F = f_j + Phi (1-nu)/2 (f_{j+1} - f_j) (identical fluxes, checked with SymPy).
     *
     * Note: dx is the length of the cells used to evaluate the flux (data.cell_length):
     *  - finest-level length when fluxes are evaluated at max level (--finer-level-flux=-1, s_hat = s),
     *  - current-level length for direct evaluation (--finer-level-flux=0, s_hat = 0).
     *
     * Fix w.r.t. the original version: all correction terms are now multiplied by V
     * (they were only correct for V = 1).
     */
    template <std::size_t order>
    constexpr std::size_t os_stencil_size()
    {
        return 2 * (order / 2 + order % 2);
    }

    template <class Field, std::size_t order>
    auto make_convection_os(double& dt, const VelocityVector<Field::dim>& velocity)
    {
        static_assert(order >= 1 && order <= 3, "OS schemes are implemented for order 1 to 3");
        static constexpr std::size_t dim          = Field::dim;
        static constexpr std::size_t stencil_size = os_stencil_size<order>();

        using cfg = FluxConfig<SchemeType::NonLinear, stencil_size, Field, Field>;

        samurai::FluxDefinition<cfg> osnl;

        samurai::static_for<0, dim>::apply( // for each positive Cartesian direction 'd'
            [&](auto integral_constant_d)
            {
                static constexpr int d = decltype(integral_constant_d)::value;

                static constexpr std::size_t j = (order / 2 + order % 2) - 1;

                if (velocity(d) < 0)
                {
                    throw std::invalid_argument("make_convection_os: only V >= 0 is implemented");
                }

                osnl[d].cons_flux_function = [&](FluxValue<cfg>& flux, const StencilData<cfg>& data, const StencilValues<cfg>& u)
                {
                    const double V  = velocity(d);
                    const double dx = data.cell_length;
                    const double nu = (V * dt) / dx;

                    double f = u[j];
                    if constexpr (order > 1)
                    {
                        const double c2 = 0.5 * (nu - 1);
                        f += c2 * (u[j] - u[j + 1]);
                    }
                    if constexpr (order > 2)
                    {
                        const double c3 = (nu - 1) * (nu + 1) / 6.;
                        f += c3 * (u[j - 1] - 2. * u[j] + u[j + 1]);
                    }
                    flux = V * f;
                };
            });

        auto scheme = make_flux_based_scheme(osnl);
        scheme.set_name("convection");
        return scheme;
    }

} // end namespace samurai
