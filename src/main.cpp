// SDL2 demo: drag shapes with the mouse. Window = world coords (y down, px).
#include <SDL2/SDL.h>

#include <cstdio>
#include <unordered_map>
#include <vector>

#include "physics.hpp"

namespace {

constexpr int kW = 1280, kH = 720;

struct SDLColor { Uint8 r, g, b; };

SDL_Color toSDL(SDLColor c) { return {c.r, c.g, c.b, 255}; }

void fillFan(SDL_Renderer* r, const std::vector<Vec2>& pts, SDLColor color) {
    if (pts.size() < 3) return;
    Vec2 c;
    for (const Vec2& p : pts) c += p;
    c = c * (1.0 / static_cast<double>(pts.size()));
    std::vector<SDL_Vertex> tris;
    tris.reserve((pts.size() - 2) * 3);
    SDL_Color scol = toSDL(color);
    auto push = [&](const Vec2& p) {
        tris.push_back({{float(p.x), float(p.y)}, scol, {0, 0}});
    };
    for (size_t i = 0; i < pts.size(); ++i) {
        push(c);
        push(pts[i]);
        push(pts[(i + 1) % pts.size()]);
    }
    SDL_RenderGeometry(r, nullptr, tris.data(), (int)tris.size(), nullptr, 0);
}

void drawWorld(SDL_Renderer* r, World& world, const std::unordered_map<int, SDLColor>& colors) {
    SDL_SetRenderDrawColor(r, 24, 26, 32, 255);
    SDL_RenderClear(r);

    for (const auto& ub : world.bodies()) {
        const Body& b = *ub;
        SDLColor col = colors.count(b.id) ? colors.at(b.id) : SDLColor{120, 160, 200};
        bool grabbed = world.grabbed() == &b;

        if (b.isCircle) {
            std::vector<Vec2> pts;
            const int kSeg = 48;
            for (int i = 0; i < kSeg; ++i) {
                double a = 2.0 * M_PI * i / kSeg;
                pts.push_back(b.pos + Vec2{std::cos(a), std::sin(a)} * b.radius);
            }
            fillFan(r, pts, col);
            for (int i = 0; i <= kSeg; ++i)
                SDL_RenderDrawLine(r, (int)pts[i % kSeg].x, (int)pts[i % kSeg].y,
                                   (int)pts[(i + 1) % kSeg].x, (int)pts[(i + 1) % kSeg].y);
        } else {
            for (const auto& part : b.parts) {
                std::vector<Vec2> wp;
                for (const Vec2& v : part) wp.push_back(b.toWorld(v));
                fillFan(r, wp, col);
                for (size_t i = 0; i < wp.size(); ++i)
                    SDL_RenderDrawLine(r, (int)wp[i].x, (int)wp[i].y,
                                       (int)wp[(i + 1) % wp.size()].x, (int)wp[(i + 1) % wp.size()].y);
            }
        }
        if (grabbed) {
            SDL_SetRenderDrawColor(r, 255, 255, 255, 255);
            if (b.isCircle) {
                const int kSeg = 48;
                for (int i = 0; i < kSeg; ++i) {
                    Vec2 p1 = b.pos + Vec2{std::cos(2 * M_PI * i / kSeg), std::sin(2 * M_PI * i / kSeg)} * (b.radius + 3);
                    Vec2 p2 = b.pos + Vec2{std::cos(2 * M_PI * (i + 1) / kSeg), std::sin(2 * M_PI * (i + 1) / kSeg)} * (b.radius + 3);
                    SDL_RenderDrawLine(r, (int)p1.x, (int)p1.y, (int)p2.x, (int)p2.y);
                }
            } else {
                for (const auto& part : b.parts)
                    for (size_t i = 0; i < part.size(); ++i) {
                        Vec2 p1 = b.toWorld(part[i]) ;
                        Vec2 p2 = b.toWorld(part[(i + 1) % part.size()]);
                        // inflate slightly from centroid for visibility
                        p1 = b.pos + (p1 - b.pos) * 1.03;
                        p2 = b.pos + (p2 - b.pos) * 1.03;
                        SDL_RenderDrawLine(r, (int)p1.x, (int)p1.y, (int)p2.x, (int)p2.y);
                    }
            }
        }
    }

    SDL_RenderPresent(r);
}

World buildScene(std::unordered_map<int, SDLColor>& colors) {
    World w;
    const double density = 0.001;

    auto colorize = [&](Body& b, SDLColor c) { colors[b.id] = c; };

    // floor + walls (static)
    colorize(w.addBody(Body::makePolygon({640, 700}, {{-640, -20}, {640, -20}, {640, 20}, {-640, 20}}, 1, true)),
             SDLColor{70, 74, 84});
    colorize(w.addBody(Body::makePolygon({-10, 360}, {{-10, -370}, {10, -370}, {10, 370}, {-10, 370}}, 1, true)),
             SDLColor{70, 74, 84});
    colorize(w.addBody(Body::makePolygon({1290, 360}, {{-10, -370}, {10, -370}, {10, 370}, {-10, 370}}, 1, true)),
             SDLColor{70, 74, 84});

    // ramp
    Body ramp = Body::makePolygon({300, 560}, {{-220, -12}, {220, -12}, {220, 12}, {-220, 12}}, 1, true);
    ramp.angle = -0.25;
    colorize(w.addBody(std::move(ramp)), SDLColor{70, 74, 84});

    // ceiling bar for pendulums
    Body& ceiling = w.addBody(Body::makePolygon({900, 60}, {{-260, -14}, {260, -14}, {260, 14}, {-260, 14}}, 1, true));
    colorize(ceiling, SDLColor{70, 74, 84});

    // box stack
    for (int i = 0; i < 3; ++i)
        colorize(w.addBody(Body::makePolygon({1050.0, 655.0 - i * 46}, {{-30, -22}, {30, -22}, {30, 22}, {-30, 22}}, density)),
                 SDLColor{90, 170, 110});

    // concave L-shape (6 verts)
    std::vector<Vec2> lshape = {{-60, -60}, {60, -60}, {60, -10}, {0, -10}, {0, 60}, {-60, 60}};
    colorize(w.addBody(Body::makePolygon({520, 300}, lshape, density)), SDLColor{200, 120, 90});

    // circles
    colorize(w.addBody(Body::makeCircle({760, 200}, 34, density)), SDLColor{110, 140, 220});
    colorize(w.addBody(Body::makeCircle({860, 300}, 24, density)), SDLColor{110, 200, 220});
    colorize(w.addBody(Body::makeCircle({180, 200}, 40, density)), SDLColor{220, 180, 90});

    // single pendulum: bob on ceiling
    Body& bob1 = w.addBody(Body::makeCircle({760, 260}, 26, density * 3));
    colorize(bob1, SDLColor{230, 130, 130});
    w.addJoint(PivotJoint::create(ceiling, bob1, {760, 60}));

    // double pendulum
    Body& mid = w.addBody(Body::makeCircle({1020, 140}, 18, density * 2));
    colorize(mid, SDLColor{190, 130, 230});
    Body& bob2 = w.addBody(Body::makeCircle({1020, 260}, 18, density * 2));
    colorize(bob2, SDLColor{130, 230, 160});
    w.addJoint(PivotJoint::create(ceiling, mid, {1020, 60}));
    w.addJoint(PivotJoint::create(mid, bob2, {1020, 140}));

    return w;
}

} // namespace

int main() {
    if (SDL_Init(SDL_INIT_VIDEO) != 0) {
        std::printf("SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }
    SDL_Window* win = SDL_CreateWindow("2D Physics Engine — drag shapes with the mouse",
                                       SDL_WINDOWPOS_CENTERED, SDL_WINDOWPOS_CENTERED, kW, kH, 0);
    SDL_Renderer* ren = SDL_CreateRenderer(win, -1, SDL_RENDERER_ACCELERATED | SDL_RENDERER_PRESENTVSYNC);
    if (!ren) ren = SDL_CreateRenderer(win, -1, SDL_RENDERER_SOFTWARE);

    std::unordered_map<int, SDLColor> colors;
    World world = buildScene(colors);

    bool running = true;
    Uint64 prev = SDL_GetPerformanceCounter();
    const Uint64 freq = SDL_GetPerformanceFrequency();
    double accumulator = 0;
    const double fixedDt = 1.0 / 120.0;

    while (running) {
        Uint64 now = SDL_GetPerformanceCounter();
        double frameTime = double(now - prev) / freq;
        prev = now;
        if (frameTime > 0.05) frameTime = 0.05;
        accumulator += frameTime;

        SDL_Event e;
        while (SDL_PollEvent(&e)) {
            if (e.type == SDL_QUIT) running = false;
            else if (e.type == SDL_MOUSEBUTTONDOWN && e.button.button == SDL_BUTTON_LEFT)
                world.grab({double(e.button.x), double(e.button.y)});
            else if (e.type == SDL_MOUSEBUTTONUP && e.button.button == SDL_BUTTON_LEFT)
                world.release();
            else if (e.type == SDL_MOUSEMOTION)
                world.dragTo({double(e.motion.x), double(e.motion.y)});
            else if (e.type == SDL_KEYDOWN && e.key.keysym.sym == SDLK_ESCAPE)
                running = false;
        }

        while (accumulator >= fixedDt) {
            world.step(fixedDt);
            accumulator -= fixedDt;
        }

        drawWorld(ren, world, colors);
    }

    SDL_DestroyRenderer(ren);
    SDL_DestroyWindow(win);
    SDL_Quit();
    return 0;
}