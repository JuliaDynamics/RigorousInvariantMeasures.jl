using RigorousInvariantMeasures, IntervalArithmetic
using FFTW  # triggers FFTWExt so Fourier/Chebyshev assemble methods are loaded
using Test, Documenter

DocMeta.setdocmeta!(
    RigorousInvariantMeasures,
    :DocTestSetup,
    :(using RigorousInvariantMeasures);
    recursive = true,
    warn = false,
)

@testset "RigorousInvariantMeasures.jl" begin


    include("TestDifferentiation.jl")
    include("TestProgressBars.jl")
    include("TestBasisDefinition.jl")
    include("TestContractors.jl")
    include("TestDynamic.jl")
    include("TestDFLYCoefficients.jl")
    include("TestDFLYVarCircle.jl")
    include("TestRun/TestRunIndex.jl")
    include("TestChebyshev.jl")
    include("TestPlotsExt.jl")
    include("TestAnalyticDFLY.jl")
    include("TestSpectralCertification.jl")
    include("TestSpectralGap.jl")

    include("TestBasis/TestBasisIndex.jl")
    include("TestInterface/TestInterfaceIndex.jl")

    include("TestInducedLSV.jl")
    include("TestPwMapInducedLSV.jl")

    include("TestTrig.jl")
    include("TestUniformNoiseUlam.jl")
    include("TestUniformNoiseUlamBlock.jl")
    include("TestUlamProjectedUniformKernel.jl")
    include("TestCorrelationSequenceNoise.jl")
    include("TestNoiseKernelRegression.jl")
    include("TestNoiseSpecializedEstimate.jl")
    include("TestNoisyOperator.jl")
    include("TestResidualEstimate.jl")
    include("TestNormsOfPowers.jl")

    #include("TestSkewProductMap.jl")
    #include("TestUlam2DSP.jl")
    include("TestHigherDFLY.jl")
    include("TestWeightedOperators.jl")
    include("TestSobolevFourier.jl")
    include("TestFourierGalerkin.jl")
    include("TestLegendre.jl")
    include("TestTransferJets.jl")
    include("TestHermiteSplines.jl")
    include("TestKoopmanTransferTM.jl")
    include("TestBZConstants.jl")
    include("TestDFLYRychlik.jl")



    # @testset "Doctests" begin 
    #     if Base.VERSION >= v"1.8"
    #         # It seems that some output formats have changed from 1.7 to 1.8
    #         # therefore we use this hack to avoid failing doctests
    #         @info "The doctest implemented for version $(Base.VERSION)"
    #         doctest(RigorousInvariantMeasures)
    #     end
    # end

end
