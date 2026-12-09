// Assert-based tests for the physics engine (no SDL needed).
#include <cmath>
#include <cstdio>

#include "physics.hpp"

static int g_failures = 0;

#define CHECK(cond)                                                        \
    do {                                                                   \
        if (!(cond)) {                                                     \
            std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);    \
            g_failures++;                                                  \
        }                                                                  \
    } while (0)

static void stepN(World& w, int n, double dt = 1.0 / 120.0) {
    for (int i = 0; i < n; ++i) w.step(dt);
}

static void testEarClip() {
    // L-shape: hexagon -> 4 triangles
    std::vector<Vec2> l = {{-60, -60}, {60, -60}, {60, -10}, {0, -10}, {0, 60}, {-60, 60}};
    Body b = Body::makePolygon({0, 0}, l, 1.0);
    CHECK(b.parts.size() == 4);
    CHECK(!b.isStatic && b.invMass > 0);
    // centroid-relative: local origin must be inside the shape
    CHECK(b.contains({0, 0}));
    CHECK(!b.contains({50, 50})); // notch of the L
}

static void testRestOnGround() {
    World w;
    w.addBody(Body::makePolygon({400, 150}, {{-400, -50}, {400, -50}, {400, 50}, {-400, 50}}, 1, true));
    Body& c = w.addBody(Body::makeCircle({400, 0}, 25, 1));
    stepN(w, 1200); // 10 s
    // ground top at y=100 -> circle rests at y=75
    CHECK(std::fabs(c.vel.y) < 10);
    CHECK(std::fabs(c.pos.y - 75) < 3);
    CHECK(std::fabs(c.vel.x) < 10);
}

static void testCircleCollisionMomentum() {
    World w;
    w.gravity = {0, 0};
    Body& a = w.addBody(Body::makeCircle({0, 0}, 20, 1));
    Body& b = w.addBody(Body::makeCircle({45, 0}, 20, 1));
    a.friction = b.friction = 0;
    a.vel = {300, 0};
    stepN(w, 600);
    // momenta sum equals initial total (m * 300)
    double mA = 1.0 / a.invMass, mB = 1.0 / b.invMass;
    double total = mA * a.vel.x + mB * b.vel.x;
    CHECK(std::fabs(total - mA * 300.0) < 1e-6);
    // circles must have separated (no residual overlap)
    double dist = (b.pos - a.pos).len();
    CHECK(dist >= a.radius + b.radius - 1.0);
}

static void testPendulum() {
    World w;
    Body& anchor = w.addBody(Body::makePolygon({0, 0}, {{-20, -20}, {20, -20}, {20, 20}, {-20, 20}}, 1, true));
    Body& bob = w.addBody(Body::makeCircle({200, 0}, 15, 1));
    w.addJoint(PivotJoint::create(anchor, bob, {0, 0}));
    stepN(w, 120);
    CHECK(bob.pos.y > 0); // fell under gravity
    double dist = (bob.pos - anchor.pos).len();
    CHECK(std::fabs(dist - 200.0) < 8); // rod length held
    CHECK(bob.vel.len() < 1500);        // bounded speed (~sqrt(2gL) ~ 693)
}

static void testDoublePendulum() {
    World w;
    Body& anchor = w.addBody(Body::makePolygon({0, 0}, {{-20, -20}, {20, -20}, {20, 20}, {-20, 20}}, 1, true));
    Body& mid = w.addBody(Body::makeCircle({100, 0}, 12, 1));
    Body& bob = w.addBody(Body::makeCircle({200, 0}, 12, 1));
    w.addJoint(PivotJoint::create(anchor, mid, {0, 0}));
    w.addJoint(PivotJoint::create(mid, bob, {100, 0}));
    stepN(w, 2400); // 20 s of chaos
    CHECK(std::isfinite(bob.pos.x) && std::isfinite(bob.pos.y));
    CHECK((bob.pos - anchor.pos).len() < 320); // within 3 link lengths
    double dm = (mid.pos - anchor.pos).len();
    CHECK(std::fabs(dm - 100.0) < 8);
}

static void testPolyStackStability() {
    World w;
    w.addBody(Body::makePolygon({400, 300}, {{-400, -20}, {400, -20}, {400, 20}, {-400, 20}}, 1, true));
    for (int i = 0; i < 4; ++i)
        w.addBody(Body::makePolygon({400, 250.0 - i * 44}, {{-30, -20}, {30, -20}, {30, 20}, {-30, 20}}, 0.001));
    stepN(w, 1200);
    for (auto& ub : w.bodies()) {
        if (ub->isStatic) continue;
        CHECK(std::fabs(ub->vel.y) < 15);
        CHECK(std::fabs(ub->pos.y - 250) < 250); // didn't sink or explode
    }
}

int main() {
    testEarClip();
    testRestOnGround();
    testCircleCollisionMomentum();
    testPendulum();
    testDoublePendulum();
    testPolyStackStability();
    if (g_failures == 0) {
        std::printf("All tests passed.\n");
        return 0;
    }
    std::printf("%d failure(s).\n", g_failures);
    return 1;
}