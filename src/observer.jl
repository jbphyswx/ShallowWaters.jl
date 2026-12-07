"""
    observe!(observer, i, u, v, η, S)

Called with the `Parameter` field `observer` before the first time step (`i = 0`) and after every time
step `i`, at model time `i*S.grid.dtint` seconds: the interior points of `u`, `v` (multiplied by
`scale`) and `η` hold the state after step `i`. Packages providing an observer add a method for its type.
"""
function observe! end
