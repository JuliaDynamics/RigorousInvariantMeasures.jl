using RigorousInvariantMeasures, IntervalArithmetic, TaylorModels, Test, Random
const IAK = IntervalArithmetic

@testset "Koopman and transfer steps on cell Taylor models" begin
    tobig(x::Interval) = interval(BigFloat, IAK.inf(x), IAK.sup(x))
    meets(a, b) = !isempty_interval(intersect_interval(tobig(a), tobig(b)))
    # the value of the cell models at the point y, from the cell containing it
    function value_at(F::CellTaylorModels{FT}, y) where {FT}
        i = clamp(floor(Int, y * F.N) + 1, 1, F.N)
        M = F.models[i]
        return M(interval(FT, y) - expansion_point(M)) + remainder(M)
    end
    maxrem(F) = maximum(M -> Float64(IAK.diam(remainder(M))), F.models)
    cellwise_product(F::CellTaylorModels{FT,M}, G) where {FT,M} =
        CellTaylorModels{FT,M}(F.N, F.p, F.models .* G.models)

    setprecision(BigFloat, 256) do
        for FT in (Float64, BigFloat)
            @testset "$FT" begin
                twopi = 2 * interval(FT, π)
                # T(x) = 2x + sin(2πx)/10: through RIM's sinpi on intervals and Taylor1, so
                # that T(0), T(1) are thin for mod1_dynamic, and through sin on Taylor models
                pert(x) = 2x + RigorousInvariantMeasures.sinpi(2x) / 10
                pert(x::TaylorModel1) = 2x + sin(twopi * x) / 10
                maps = (doubling = (mod1_dynamic(x -> 2x; full_branch = true, T = FT,
                                                 circle_smoothness = :ω), y -> 2y),
                        perturbed = (mod1_dynamic(pert; full_branch = true, T = FT,
                                                  circle_smoothness = :ω),
                                     y -> 2y + RigorousInvariantMeasures.sinpi(2y) / 10))
                N, p = 16, 6
                F = cell_taylor_models(x -> cos(twopi * x), N, p; T = FT)
                one_ = cell_taylor_models(x -> one(x), N, p; T = FT)
                f = cell_taylor_models(x -> 1 + sin(twopi * x) / 2, N, p; T = FT)
                Random.seed!(2)
                ys = rand(40)

                for (name, (D, Tb)) in pairs(maps)
                    @testset "$name" begin
                        G = koopman_step(D, F)
                        truth(y) = setprecision(BigFloat, 512) do
                            cos(2 * interval(BigFloat, π) * Tb(interval(BigFloat, y)))
                        end
                        @test all(issubset_interval(truth(y), tobig(value_at(G, y))) for y in ys)

                        L1 = transfer_step(D, one_)
                        @test in_interval(1, cell_models_integral(L1))
                        if name == :doubling
                            @test all(in_interval(1, value_at(L1, y)) for y in ys)
                        end

                        # ∫ g Lf = ∫ (g∘T) f, g = cos 2πx, f = 1 + sin(2πx)/2
                        lhs = cell_models_integral(cellwise_product(F, transfer_step(D, f)))
                        rhs = cell_models_integral(cellwise_product(koopman_step(D, F), f))
                        @test meets(lhs, rhs)

                        its = koopman_iterate(D, F, 5)
                        @info "$FT $name: remainder widths" input = maxrem(F) koopman = maxrem.(its) transfer_of_1 = maxrem(L1) duality = (Float64(IAK.diam(lhs)), Float64(IAK.diam(rhs)))
                    end
                end
                @test_throws ArgumentError koopman_step(mod1_dynamic(x -> 1.5x; T = FT), F)
            end
        end
    end
end
