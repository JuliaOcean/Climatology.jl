# Tests of the regional series in OISSTNative (src/OISSTExplorer/oisst_native_series.jl; needs Zarr for the extension): julia --startup-file=no --project=<env with Zarr> test/explorer/test_oisst_native_region.jl
# Synthetic arrays first (no data). The last testset compares one small region with the cell-by-cell series of the real
# Zarr store, read only; it is skipped when the store folder is missing (ENV["OISST_ZARR_OUT"], read only).
using Test, Dates
import Zarr      # loads the extension that holds open_store (the real-store testset below); the synthetic ones do not need it
import Climatology.OISSTExplorer: OISSTNative   # the package's module; the name is used qualified below
const FILL = OISSTNative.RAW_FILL

@testset "region_bbox" begin
    m = falses(1440, 720); m[10:12, 100:103] .= true; m[11, 101] = false
    I, J = OISSTNative.region_bbox(m); @test I == 10:12 && J == 100:103
    m1 = falses(1440, 720); m1[1440, 720] = true; @test OISSTNative.region_bbox(m1) == (1440:1440, 720:720)
    @test_throws ArgumentError OISSTNative.region_bbox(falses(1440, 720))            # no cell
    @test_throws ArgumentError OISSTNative.region_bbox(trues(10, 10))                # wrong size
end

@testset "region_mean on a small array" begin
    # 3 x 2 cells, 5 days. Raw Int16 values; weights per latitude column.
    A = Int16[0 for _ in 1:3, _ in 1:2, _ in 1:5]
    for t in 1:5, j in 1:2, i in 1:3; A[i, j, t] = Int16(1000 * j + 100 * i + t); end        # 2.01 ... in degC after decoding
    msub = trues(3, 2); w = [1.0, 0.5]; I = 1:3; J = 1:2
    sst, nv = OISSTNative.region_mean(A, I, J, msub, w, 5)
    for t in 1:5
        num = sum(w[j] * A[i, j, t] for i in 1:3, j in 1:2); den = sum(w[j] for i in 1:3, j in 1:2)
        @test sst[t] ≈ num / den * 0.01
    end
    @test nv == fill(6, 5)
    # a mask picks cells: only (2, 1) and (3, 2)
    msub2 = falses(3, 2); msub2[2, 1] = true; msub2[3, 2] = true
    sst2, nv2 = OISSTNative.region_mean(A, I, J, msub2, w, 5)
    @test sst2[1] ≈ (1.0 * A[2, 1, 1] + 0.5 * A[3, 2, 1]) / 1.5 * 0.01; @test nv2 == fill(2, 5)
    # a fill code leaves the sum and the weights, on that day only; the counts follow
    B = copy(A); B[1, 1, 2] = FILL; B[2, 2, 2] = FILL; B[1, 1, 4] = FILL
    sst3, nv3 = OISSTNative.region_mean(B, I, J, msub, w, 5)
    @test nv3 == [6, 4, 6, 5, 6]
    num = sum(w[j] * B[i, j, 2] for i in 1:3, j in 1:2 if B[i, j, 2] != FILL); den = sum(w[j] for i in 1:3, j in 1:2 if B[i, j, 2] != FILL)
    @test sst3[2] ≈ num / den * 0.01
    @test sst3[1] == sst[1] && sst3[3] == sst[3]
    # every cell missing on a day: NaN and a count of 0
    C = copy(A); C[:, :, 3] .= FILL
    sst4, nv4 = OISSTNative.region_mean(C, I, J, msub, w, 5); @test isnan(sst4[3]) && nv4[3] == 0 && !any(isnan, sst4[[1, 2, 4, 5]])
    # blocks: any block size gives the same answer, and progress is reported once per block, ending at 1
    for blk in (1, 2, 3, 5, 100)
        fr = Float64[]; s5, n5 = OISSTNative.region_mean(B, I, J, msub, w, 5; block = blk, progress = f -> push!(fr, f))
        @test isequal(s5, sst3) && n5 == nv3; @test length(fr) == cld(5, blk) && last(fr) == 1.0 && issorted(fr)
    end
    # a one-cell mask is that cell's own value; a sub-box (I, J not starting at 1) reads the right cells
    one = falses(1, 1); one[1, 1] = true
    s6, _ = OISSTNative.region_mean(A, 2:2, 2:2, one, [3.0], 5); @test s6 ≈ Float64.(A[2, 2, :]) .* 0.01
    # errors
    @test_throws DimensionMismatch OISSTNative.region_mean(A, I, J, trues(2, 2), w, 5)
    @test_throws DimensionMismatch OISSTNative.region_mean(A, I, J, msub, [1.0], 5)
    @test_throws ArgumentError OISSTNative.region_mean(A, I, J, falses(3, 2), w, 5)
end

@testset "region_series vs the cell-by-cell series (real store, read only)" begin
    dir = get(ENV, "OISST_ZARR_OUT", "")
    if !isdir(dir)
        @info "Zarr store not found (set ENV[\"OISST_ZARR_OUT\"] to its folder); skipped" dir
    else
        s = OISSTNative.open_store(dir)
        mask = falses(1440, 720)
        a = OISSTNative.cell_at(200.0, 20.0); b = OISSTNative.cell_at(201.0, 21.0)
        mask[a.i:b.i, a.j:b.j] .= true                                              # about 5 x 5 cells, open ocean
        mask[a.i + 1, a.j + 1] = false                                              # a hole: the mask is used as given
        r = OISSTNative.region_series(s, mask)
        @test length(r.sst) == length(s.dates) == length(r.n_valid)
        @test r.cells == count(mask); @test r.lon[1] ≈ a.lon && r.lon[2] ≈ b.lon; @test r.lat[1] ≈ a.lat && r.lat[2] ≈ b.lat
        @test all(==(count(mask)), r.n_valid)                                       # open ocean: the count never changes
        cells = [OISSTNative.cell_at(OISSTNative.LON0 + OISSTNative.DEG * (c[1] - 1), OISSTNative.LAT0 + OISSTNative.DEG * (c[2] - 1)) for c in findall(mask)]
        ys = [OISSTNative.series(s, c) for c in cells]; w = [cosd(c.lat) for c in cells]
        ref = [sum(w[k] * ys[k][t] for k in eachindex(ys)) / sum(w) for t in eachindex(s.dates)]
        @test maximum(abs.(r.sst .- ref)) < 1e-4                                    # Float32 decode versus Float64 sums
        # progress and a different block size give the same series
        fr = Float64[]; r2 = OISSTNative.region_series(s, mask; block = 1000, progress = f -> push!(fr, f))
        @test isequal(r2.sst, r.sst) && last(fr) == 1.0
        # a mask that mixes land and sea: land cells are missing on every day and never enter the mean
        mask2 = falses(1440, 720); c0 = OISSTNative.cell_at(0.0, 5.0); c1 = OISSTNative.cell_at(10.0, 10.0)   # Gulf of Guinea and West Africa
        mask2[c0.i:c1.i, c0.j:c1.j] .= true
        r3 = OISSTNative.region_series(s, mask2)
        land = [all(isnan, OISSTNative.series(s, OISSTNative.cell_at(OISSTNative.LON0 + OISSTNative.DEG * (c[1] - 1), OISSTNative.LAT0 + OISSTNative.DEG * (c[2] - 1)))) for c in findall(mask2)]
        println("mixed mask: ", count(mask2), " cells, ", count(land), " land; valid per day ", extrema(r3.n_valid))
        @test count(land) > 0 && count(.!land) > 0; @test all(==(count(.!land)), r3.n_valid); @test !any(isnan, r3.sst)
    end
end
