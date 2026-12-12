// Cache the isolated lens layer, including edge retraces and the lensed sky.
// Keep the opaque depth bit in the sign of coverage, as in the trace prepass.
#include "black_hole_resolve.hlsli"

float4 main(PSInput input) : SV_Target0
{
    PSOutput layer = resolve_lens(input);
    return float4(layer.color.rgb, layer.depth > 0.0 ? -layer.color.a : layer.color.a);
}
