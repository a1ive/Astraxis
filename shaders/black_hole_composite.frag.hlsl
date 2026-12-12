#include "black_hole_resolve.hlsli"

PSOutput main(PSInput input)
{
    return resolve_lens(input);
}
