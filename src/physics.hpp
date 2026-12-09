// Minimal 2D rigid body physics engine: circles, convex/concave polygons
// (concave via ear-clipping into convex parts), pivot joints, mouse dragging.
// Impulse-based sequential solver. No dependencies.
#pragma once

#include <cmath>
#include <memory>
#include <vector>

struct Vec2 {
    double x = 0, y = 0;
    Vec2() = default;
    Vec2(double x, double y) : x(x), y(y) {}
    Vec2 operator+(const Vec2& o) const { return {x + o.x, y + o.y}; }
    Vec2 operator-(const Vec2& o) const { return {x - o.x, y - o.y}; }
    Vec2 operator*(double s) const { return {x * s, y * s}; }
    Vec2 operator-() const { return {-x, -y}; }
    Vec2& operator+=(const Vec2& o) { x += o.x; y += o.y; return *this; }
    Vec2& operator-=(const Vec2& o) { x -= o.x; y -= o.y; return *this; }
    Vec2& operator*=(double s) { x *= s; y *= s; return *this; }
    double dot(const Vec2& o) const { return x * o.x + y * o.y; }
    double len2() const { return x * x + y * y; }
    double len() const { return std::sqrt(len2()); }
    Vec2 normalized() const {
        double l = len();
        return l > 1e-12 ? Vec2{x / l, y / l} : Vec2{};
    }
    Vec2 perp() const { return {-y, x}; }
    Vec2 rotated(double a) const {
        double c = std::cos(a), s = std::sin(a);
        return {x * c - y * s, x * s + y * c};
    }
};

inline double cross(const Vec2& a, const Vec2& b) { return a.x * b.y - a.y * b.x; }
// scalar x vector: w cross r
inline Vec2 cross(double s, const Vec2& v) { return {-s * v.y, s * v.x}; }

struct Body {
    int id = -1;
    bool isStatic = false;
    bool isCircle = false;
    double radius = 0;                        // when isCircle
    std::vector<std::vector<Vec2>> parts;     // convex polygons, local coords (when !isCircle)
    Vec2 pos{}, vel{};                        // pos = center of mass
    double angle = 0, angVel = 0;
    double invMass = 0, invI = 0;
    double friction = 0.5;

    Vec2 toWorld(const Vec2& p) const { return pos + p.rotated(angle); }
    Vec2 toLocal(const Vec2& p) const { return (p - pos).rotated(-angle); }
    // velocity of the body point at offset r from COM
    Vec2 pointVel(const Vec2& r) const { return vel + cross(angVel, r); }

    static Body makeCircle(Vec2 pos, double radius, double density, bool isStatic = false);
    // verts in local coords; body origin ends up at the area centroid.
    static Body makePolygon(Vec2 pos, std::vector<Vec2> verts, double density, bool isStatic = false);
    bool contains(const Vec2& worldPt) const;
};

// Pin/pivot joint: keeps a point on body A glued to a point on body B.
// Build one per pendulum link; chain them for double pendulums.
struct PivotJoint {
    Body* a;
    Body* b;
    Vec2 anchorA{}, anchorB{}; // local anchors

    static std::unique_ptr<PivotJoint> create(Body& a, Body& b, Vec2 worldPoint);
    void solve();
};

class World {
public:
    Vec2 gravity{0, 1200};
    int iterations = 10;

    Body& addBody(Body body);
    void addJoint(std::unique_ptr<PivotJoint> j) { joints.push_back(std::move(j)); }
    void step(double dt);

    // Mouse interaction: grab picks the topmost dynamic body under the point.
    void grab(Vec2 worldPt);
    void dragTo(Vec2 worldPt);
    void release();
    Body* grabbed() const { return mouseBody; }

    const std::vector<std::unique_ptr<Body>>& bodies() const { return bodies_; }

private:
    struct PairedManifold {
        Body* a;
        Body* b;
        Vec2 normal;      // from a to b
        Vec2 points[2];
        double separation[2];
        int n = 0;
        double pn[2] = {0, 0}; // accumulated normal impulses
        double pt[2] = {0, 0}; // accumulated friction impulses
    };

    std::vector<std::unique_ptr<Body>> bodies_;
    std::vector<std::unique_ptr<PivotJoint>> joints;
    std::vector<PairedManifold> manifolds;
    Body* mouseBody = nullptr;
    Vec2 mouseGrabLocal{}, mouseTarget{};
    int nextId = 0;

    void buildManifolds();
    void solveContact(PairedManifold& pm, double invDt);
    void solveMouse();
    void correctJointPositions();
};