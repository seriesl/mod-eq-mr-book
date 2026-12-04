#pragma once
#include <samurai/schemes/fv.hpp>

namespace samurai
{
    /**
     * One-step (Lax-Wendroff type) schemes of order 1..3 for the inviscid Burgers
     * equation  u_t + (u^2/2)_x = 0.
     *
     * Direct non-linear extension of the linear OS fluxes of convection_lin_os.hpp, as proposed by
     * Daru & Tenaud (JCP 2004, section 2.1.5, eq. (46)): each difference of f is multiplied by the
     * polynomial of the Courant number evaluated at the interface where the difference sits.
     * Orders 2 and 3 are exactly eq. (3) and eq. (46) of Daru & Tenaud. With f = u^2/2
     * and the local Courant numbers nu_{i+1/2} = dt/dx |u_i + u_{i+1}|/2, the flux at the
     * interface j+1/2 for (u_j + u_{j+1}) >= 0 reads
     *
     *   F = f_j + c2(j+1/2) (f_j - f_{j+1})
     *           + c3(j+1/2) (f_{j+1} - f_j) - c3(j-1/2) (f_j - f_{j-1})
     *
     * with c2 = (nu-1)/2, c3 = (nu-1)(nu+1)/6. For a constant velocity, these are exactly the
     * linear OS fluxes. The case (u_j + u_{j+1}) < 0 is the mirror image (i -> 2j+1-i).
     *
     * dx = data.cell_length: finest-level length with --finer-level-flux=-1 (s_hat = s),
     * current-level length with direct evaluation (s_hat = 0).
     *
     * Fix w.r.t. the original version: the physical flux f is captured by value
     * (it was captured by reference although it is a local variable that no longer
     * exists when the flux is evaluated).
     */
    template <std::size_t order>
    constexpr std::size_t os_nonlin_stencil_size()
    {
        return 2 * (order / 2 + order % 2);
    }

    template <class Field, std::size_t order>
    auto make_convection_os(const double& dt)
    {
        static_assert(order >= 1 && order <= 3, "OS schemes are implemented for order 1 to 3");
        static constexpr std::size_t dim          = Field::dim;
        static constexpr std::size_t stencil_size = os_nonlin_stencil_size<order>();
        using input_field_t                       = Field;
        using output_field_t                      = Field;

        using cfg = FluxConfig<SchemeType::NonLinear, stencil_size, output_field_t, input_field_t>;

        samurai::FluxDefinition<cfg> os;

        samurai::static_for<0, dim>::apply( // for each positive Cartesian direction 'd'
            [&](auto _d)
            {
                static constexpr int d = _d();

                static constexpr std::size_t j = (order / 2 + order % 2) - 1;

                auto f = [](auto u) -> FluxValue<cfg>
                {
                    return 0.5 * u * u;
                };

                os[d].cons_flux_function = [&dt, f](FluxValue<cfg>& flux, const StencilData<cfg>& data, const StencilValues<cfg>& u)
                {
                    const double dx = data.cell_length;

                    // local Courant numbers at the interfaces l+1/2 of the stencil
                    std::array<double, stencil_size - 1> nu;
                    for (std::size_t l = 0; l < stencil_size - 1; ++l)
                    {
                        nu[l] = (dt / dx) * 0.5 * std::abs(u[l] + u[l + 1]);
                    }

                    if ((u[j] + u[j + 1]) >= 0)
                    {
                        flux = f(u[j]);
                        if constexpr (order > 1)
                        {
                            const double c2 = 0.5 * (nu[j] - 1);
                            flux += c2 * (f(u[j]) - f(u[j + 1]));
                        }
                        if constexpr (order > 2)
                        {
                            const double c3jp12 = (nu[j] - 1) * (nu[j] + 1) / 6.;
                            const double c3jm12 = (nu[j - 1] - 1) * (nu[j - 1] + 1) / 6.;
                            flux += c3jp12 * (f(u[j + 1]) - f(u[j])) - c3jm12 * (f(u[j]) - f(u[j - 1]));
                        }
                    }
                    else
                    {
                        flux = f(u[j + 1]);
                        if constexpr (order > 1)
                        {
                            const double c2 = 0.5 * (nu[j] - 1);
                            flux += c2 * (f(u[j + 1]) - f(u[j]));
                        }
                        if constexpr (order > 2)
                        {
                            const double c3jp12 = (nu[j] - 1) * (nu[j] + 1) / 6.;
                            const double c3jm12 = (nu[j + 1] - 1) * (nu[j + 1] + 1) / 6.;
                            flux += c3jp12 * (f(u[j]) - f(u[j + 1])) - c3jm12 * (f(u[j + 1]) - f(u[j + 2]));
                        }
                    }
                };
            });

        auto scheme = make_flux_based_scheme(os);
        scheme.set_name("convection");
        return scheme;
    }

} // end namespace samurai
