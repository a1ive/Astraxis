// Reapply the cached layer with the original blend and reversed-Z test.
// Foreground bodies and the jet stay live even on a cache hit.
#include "common.hlsli"

FRAGMENT_TEXTURE(Texture2D, u_layer, u_point, 0);
cbuffer Uniforms : register(b0, space3)
{
    float4 u_params; // y = depth of opaque hits
};

struct PSOutput
{
    float4 color : SV_Target0;
    float depth  : SV_Depth;
};

PSOutput main(float4 position : SV_Position, float2 uv : TEXCOORD0)
{
    float4 layer = u_layer.SampleLevel(u_point, uv, 0);
    if (layer.a == 0.0) {
        discard;
    }
    PSOutput output;
    output.color = float4(layer.rgb, abs(layer.a));
    output.depth = layer.a < 0.0 ? u_params.y : 0.0;
    return output;
}
