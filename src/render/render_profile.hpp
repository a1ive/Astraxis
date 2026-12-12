#pragma once

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_hints.h>
#include <SDL3/SDL_log.h>
#include <SDL3/SDL_stdinc.h>
#include <SDL3/SDL_timer.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace astraxis {

enum class LensWork { None, Trace, Reuse, Resolve, Cached };

// Per output. Measure CPU work and command recording without stalling the GPU.
// SDL 3.4 exposes debug groups but no timestamp queries. Use the matching groups
// in a GPU capture for device timings. Keep stage calls in a fixed order.
class RenderProfile {
public:
    void begin(SDL_GPUCommandBuffer* cmd)
    {
        static const bool enabled = SDL_GetHintBoolean("ASTRAXIS_PROFILE", false);
        if (!enabled) {
            return;
        }
        m_cmd = cmd;
        m_index = 0;
        const Uint64 now = SDL_GetTicksNS();
        if (m_previous != 0) {
            m_intervals[m_frames++] = now - m_previous;
        }
        m_previous = now;
    }

    void stage(const char* name)
    {
        if (!m_cmd) {
            return;
        }
        stop();
        if (m_index == m_stages.size()) {
            m_stages.push_back({name, 0});
        }
        ++m_index;
        SDL_PushGPUDebugGroup(m_cmd, name);
        m_start = SDL_GetTicksNS();
        m_open = true;
    }

    void stop()
    {
        if (m_open) {
            m_stages[m_index - 1].ns += SDL_GetTicksNS() - m_start;
            SDL_PopGPUDebugGroup(m_cmd);
            m_open = false;
        }
    }

    void lens(LensWork work, const SDL_Rect& rect, uint32_t width, uint32_t height)
    {
        if (!m_cmd || work == LensWork::None) {
            return;
        }
        ++m_lens_frames;
        m_traces += work == LensWork::Trace;
        m_resolves += work == LensWork::Resolve;
        m_hits += work == LensWork::Cached;
        m_coverage += double(rect.w) * rect.h / (double(width) * height);
    }

    void finish(uint32_t width, uint32_t height)
    {
        if (!m_cmd) {
            return;
        }
        stop();
        m_cmd = nullptr;
        ++m_samples;
        if (m_frames < m_intervals.size()) {
            return;
        }
        std::sort(m_intervals.begin(), m_intervals.end());
        std::string times;
        for (Stage& s : m_stages) {
            char entry[96];
            SDL_snprintf(entry, sizeof(entry), " %s=%.3f", s.name, static_cast<double>(s.ns) / (1e6 * m_samples));
            times += entry;
            s.ns = 0;
        }
        SDL_Log("Profile %p %ux%u | frame interval ms p50/p95/p99 %.2f/%.2f/%.2f | CPU mean ms%s",
                static_cast<void*>(this), width, height, m_intervals[49] / 1e6, m_intervals[94] / 1e6,
                m_intervals[98] / 1e6, times.c_str());
        if (m_lens_frames) {
            SDL_Log("Lens %p | draws=%u traces=%u layer builds=%u layer hits=%u mean scissor=%.3f%%",
                    static_cast<void*>(this), m_lens_frames, m_traces, m_resolves, m_hits,
                    100.0 * m_coverage / m_lens_frames);
            m_lens_frames = m_traces = m_resolves = m_hits = 0;
            m_coverage = 0.0;
        }
        m_samples = 0;
        m_frames = 0;
    }

private:
    struct Stage {
        const char* name;
        Uint64 ns;
    };
    std::vector<Stage> m_stages;
    std::array<Uint64, 100> m_intervals{};
    SDL_GPUCommandBuffer* m_cmd = nullptr;
    Uint64 m_previous = 0;
    Uint64 m_start = 0;
    size_t m_index = 0;
    size_t m_frames = 0;
    unsigned m_samples = 0;
    unsigned m_lens_frames = 0;
    unsigned m_traces = 0;
    unsigned m_resolves = 0;
    unsigned m_hits = 0;
    double m_coverage = 0.0;
    bool m_open = false;
};

} // namespace astraxis
