# Check that every rendered example page in docs/src/examples matches its source: the SHA-256
# recorded in the page header (written by docs/render_examples.jl) must be that of the
# current examples/<name>.jl. Exits with status 1 and lists the stale pages otherwise.
# Uses only the standard library:
#
#     julia docs/check_examples.jl

using SHA

const ROOT = normpath(joinpath(@__DIR__, ".."))
const OUT = joinpath(ROOT, "docs", "src", "examples")

stale = String[]
pages = filter(f -> endswith(f, ".md") && f != "index.md", readdir(OUT))
for page in pages
    m = match(r"<!-- source: (\S+) sha256: ([0-9a-f]{64}) -->", read(joinpath(OUT, page), String))
    if m === nothing
        push!(stale, "$page: no source header")
        continue
    end
    src = joinpath(ROOT, m.captures[1])
    if !isfile(src)
        push!(stale, "$page: source $(m.captures[1]) is missing")
    elseif bytes2hex(open(sha256, src)) != m.captures[2]
        push!(stale, "$page: $(m.captures[1]) changed since the page was rendered")
    end
end
if isempty(stale)
    println("all $(length(pages)) example pages match their sources")
else
    println("stale example pages; rerun docs/render_examples.jl for them:")
    foreach(s -> println("  ", s), stale)
    exit(1)
end
