#include "physics.hpp"

#include <algorithm>

namespace {

constexpr double kSlop = 0.5;        // allowed penetration (px)
constexpr double kBaumgarte = 0.2;   // position error correction factor
constexpr double kMaxMouseSpeed = 2500;

double signedArea(const std::vector<Vec2>& v) {
    double a = 0;
    for (size_t i = 0; i < v.size(); ++i) a += cross(v[i], v[(i + 1) % v.size()]);
    return a * 0.5;
}

Vec2 polygonCentroid(const std::vector<Vec2>& v) {
    double area = 0;
    Vec2 c;
    for (size_t i = 0; i < v.size(); ++i) {
        const Vec2& p1 = v[i];
        const Vec2& p2 = v[(i + 1) % v.size()];
        double tri = cross(p1, p2) * 0.5;
        area += tri;
        c += (p1 + p2) * (tri / 3.0);
    }
    return area != 0 ? c * (1.0 / area) : v[0];
}

// Moment of inertia of a CCW polygon about its centroid.
double polygonInertia(const std::vector<Vec2>& v, double density) {
    double area = 0, inertia = 0;
    Vec2 centroid;
    for (size_t i = 0; i < v.size(); ++i) {
        const Vec2& p1 = v[i];
        const Vec2& p2 = v[(i + 1) % v.size()];
        double c = cross(p1, p2);
        double tri = c * 0.5;
        area += tri;
        centroid += (p1 + p2) * (tri / 3.0);
        inertia += c * (p1.dot(p1) + p1.dot(p2) + p2.dot(p2)) / 12.0;
    }
    centroid *= 1.0 / area;
    double mass = density * area;
    inertia *= density;
    inertia -= mass * centroid.dot(centroid); // shift origin -> centroid
    return inertia;
}

bool pointInTri(const Vec2& p, const Vec2& a, const Vec2& b, const Vec2& c) {
    return cross(b - a, p - a) >= 0 && cross(c - b, p - b) >= 0 && cross(a - c, p - c) >= 0;
}

// Ear clipping triangulation of a simple polygon (assumes CCW).
std::vector<std::vector<Vec2>> earClip(const std::vector<Vec2>& poly) {
    std::vector<std::vector<Vec2>> out;
    size_t n = poly.size();
    if (n < 3) return out;
    std::vector<size_t> idx(n);
    for (size_t i = 0; i < n; ++i) idx[i] = i;
    int guard = 0;
    while (idx.size() > 3 && guard++ < 10000) {
        bool earFound = false;
        for (size_t i = 0; i < idx.size(); ++i) {
            size_t im = (i + idx.size() - 1) % idx.size();
            size_t in = (i + 1) % idx.size();
            const Vec2& a = poly[idx[im]];
            const Vec2& b = poly[idx[i]];
            const Vec2& c = poly[idx[in]];
            if (cross(b - a, c - b) <= 0) continue; // reflex corner
            bool blocked = false;
            for (size_t j : idx) {
                if (j == idx[im] || j == idx[i] || j == idx[in]) continue;
                if (pointInTri(poly[j], a, b, c)) { blocked = true; break; }
            }
            if (blocked) continue;
            out.push_back({a, b, c});
            idx.erase(idx.begin() + static_cast<long>(i));
            earFound = true;
            break;
        }
        // shortcut: degenerate/self-intersecting input with no valid ear;
        // dump the remainder as one part. Upgrade: proper decomposition.
        if (!earFound) break;
    }
    if (idx.size() >= 3) {
        std::vector<Vec2> tri;
        for (size_t j : idx) tri.push_back(poly[j]);
        out.push_back(tri);
    }
    return out;
}

struct Manifold {
    Vec2 normal; // from A toward B
    Vec2 points[2];
    double separation[2];
    int n = 0;
};

bool collideCircles(const Body& A, const Body& B, Manifold& m) {
    Vec2 d = B.pos - A.pos;
    double rSum = A.radius + B.radius;
    double d2 = d.len2();
    if (d2 > rSum * rSum) return false;
    double dist = std::sqrt(d2);
    m.normal = dist > 1e-9 ? d * (1.0 / dist) : Vec2(0, -1);
    m.n = 1;
    m.points[0] = A.pos + m.normal * (A.radius - 0.5 * (rSum - dist));
    m.separation[0] = dist - rSum;
    return true;
}

struct Sep {
    double s = -1e30;
    size_t edge = 0;
};

// SAT separation of convex polygon A against convex polygon B (world space).
Sep maxSeparation(const std::vector<Vec2>& A, const std::vector<Vec2>& B) {
    Sep best;
    for (size_t i = 0; i < A.size(); ++i) {
        Vec2 a = A[i], b = A[(i + 1) % A.size()];
        Vec2 e = b - a;
        Vec2 n(e.y, -e.x); // outward normal for CCW winding
        n = n.normalized();
        double s = 1e30;
        for (const Vec2& v : B) s = std::min(s, n.dot(v - a));
        if (s > best.s) { best.s = s; best.edge = i; }
    }
    return best;
}

// keeps portion of segment in[0]->in[1] where dot(n, p) <= offset
int clipHalfPlane(const Vec2& n, double offset, const Vec2 in[2], Vec2 out[2]) {
    Vec2 tmp[3];
    int cnt = 0;
    double d0 = n.dot(in[0]) - offset, d1 = n.dot(in[1]) - offset;
    if (d0 <= 0) tmp[cnt++] = in[0];
    if (d1 <= 0) tmp[cnt++] = in[1];
    if (d0 * d1 < 0) {
        double t = d0 / (d0 - d1);
        tmp[cnt++] = in[0] + (in[1] - in[0]) * t;
    }
    for (int i = 0; i < std::min(cnt, 2); ++i) out[i] = tmp[i];
    return std::min(cnt, 2);
}

// Convex-convex collision via SAT + reference/incident edge clipping.
// Both vertex lists in world space, CCW. Normal A->B.
bool collideConvex(const std::vector<Vec2>& A, const std::vector<Vec2>& B, Manifold& m) {
    Sep sa = maxSeparation(A, B);
    if (sa.s > 0) return false;
    Sep sb = maxSeparation(B, A);
    if (sb.s > 0) return false;

    const std::vector<Vec2> *ref, *inc;
    bool flip;
    if (sb.s > sa.s + 0.1) { ref = &B; inc = &A; flip = true; }
    else { ref = &A; inc = &B; flip = false; }

    Sep rs = maxSeparation(*ref, *inc);
    Vec2 r1 = (*ref)[rs.edge];
    Vec2 r2 = (*ref)[(rs.edge + 1) % ref->size()];
    Vec2 re = r2 - r1;
    Vec2 n(re.y, -re.x);
    n = n.normalized();
    Vec2 t = re.normalized();

    // incident edge: most anti-parallel to the reference normal
    double worst = 1e30;
    Vec2 i1, i2;
    for (size_t i = 0; i < inc->size(); ++i) {
        Vec2 a = (*inc)[i];
        Vec2 b = (*inc)[(i + 1) % inc->size()];
        Vec2 e = b - a;
        Vec2 inorm(e.y, -e.x);
        inorm = inorm.normalized();
        double d = n.dot(inorm);
        if (d < worst) { worst = d; i1 = a; i2 = b; }
    }

    Vec2 c[2] = {i1, i2}, clipped[2];
    if (clipHalfPlane(-t, -t.dot(r1), c, clipped) < 2) return false;
    c[0] = clipped[0]; c[1] = clipped[1];
    if (clipHalfPlane(t, t.dot(r2), c, clipped) < 2) return false;

    m.normal = flip ? -n : n;
    m.n = 0;
    for (int i = 0; i < 2; ++i) {
        double s = n.dot(c[i] - r1);
        if (s <= 0) { m.points[m.n] = c[i]; m.separation[m.n] = s; m.n++; }
    }
    if (m.n == 0) { // fallback: keep the incident points with clamped separation
        m.points[0] = i1; m.separation[0] = std::min(0.0, n.dot(i1 - r1));
        m.points[1] = i2; m.separation[1] = std::min(0.0, n.dot(i2 - r1));
        m.n = 2;
    }
    return true;
}

// Convex polygon part (world space, CCW) vs circle. Normal polygon->circle.
bool collideConvexCircle(const std::vector<Vec2>& wP, const Body& C, Manifold& m) {
    double r = C.radius;
    double bestSep = -1e30;
    Vec2 bestN;
    for (size_t i = 0; i < wP.size(); ++i) {
        Vec2 a = wP[i], b = wP[(i + 1) % wP.size()];
        Vec2 e = b - a;
        Vec2 n(e.y, -e.x);
        n = n.normalized();
        double s = n.dot(C.pos - a);
        if (s > bestSep) { bestSep = s; bestN = n; }
    }
    if (bestSep > r) return false;
    m.n = 1;
    if (bestSep < 1e-6) { // circle center inside convex part: push out along best face
        m.normal = bestN;
        m.points[0] = C.pos - bestN * r;
        m.separation[0] = bestSep - r;
        return true;
    }
    // closest point on the part to the circle center
    Vec2 q;
    double bestD2 = 1e30;
    for (size_t i = 0; i < wP.size(); ++i) {
        const Vec2& a = wP[i];
        const Vec2& b = wP[(i + 1) % wP.size()];
        Vec2 ab = b - a;
        double l2 = ab.len2();
        double tt = l2 > 1e-12 ? std::clamp((C.pos - a).dot(ab) / l2, 0.0, 1.0) : 0;
        Vec2 cand = a + ab * tt;
        double d2 = (C.pos - cand).len2();
        if (d2 < bestD2) { bestD2 = d2; q = cand; }
    }
    double dist = std::sqrt(bestD2);
    if (dist > r) return false;
    Vec2 dir = dist > 1e-9 ? (C.pos - q) * (1.0 / dist) : bestN;
    m.normal = dir;
    m.points[0] = q;
    m.separation[0] = dist - r;
    return true;
}

// Collects all manifolds for a body pair. Normals always A->B.
// Compound (polyset) bodies: convex SAT runs per part pair, never across
// internal ear-clipping diagonals.
void collidePair(const Body& A, const Body& B, std::vector<Manifold>& out) {
    if (A.isCircle && B.isCircle) {
        Manifold m;
        if (collideCircles(A, B, m)) out.push_back(m);
        return;
    }
    if (A.isCircle || B.isCircle) {
        const Body& C = A.isCircle ? A : B;
        const Body& P = A.isCircle ? B : A;
        bool have = false;
        Manifold best;
        for (const auto& part : P.parts) {
            std::vector<Vec2> w;
            w.reserve(part.size());
            for (const Vec2& v : part) w.push_back(P.toWorld(v));
            Manifold m;
            if (collideConvexCircle(w, C, m) && (!have || m.separation[0] > best.separation[0])) {
                best = m;
                have = true;
            }
        }
        if (!have) return;
        if (A.isCircle) best.normal = -best.normal; // polygon->circle must become A->B
        out.push_back(best);
        return;
    }
    for (const auto& pa : A.parts) {
        std::vector<Vec2> wa;
        wa.reserve(pa.size());
        for (const Vec2& v : pa) wa.push_back(A.toWorld(v));
        for (const auto& pb : B.parts) {
            std::vector<Vec2> wb;
            wb.reserve(pb.size());
            for (const Vec2& v : pb) wb.push_back(B.toWorld(v));
            Manifold m;
            if (collideConvex(wa, wb, m)) out.push_back(m);
        }
    }
}

} // namespace

// ---------- Body ----------

Body Body::makeCircle(Vec2 pos, double radius, double density, bool isStatic) {
    Body b;
    b.isCircle = true;
    b.radius = radius;
    b.pos = pos;
    b.isStatic = isStatic;
    if (!isStatic) {
        double m = density * M_PI * radius * radius;
        b.invMass = 1.0 / m;
        b.invI = 1.0 / (0.5 * m * radius * radius);
    }
    return b;
}

Body Body::makePolygon(Vec2 pos, std::vector<Vec2> verts, double density, bool isStatic) {
    if (signedArea(verts) < 0) std::reverse(verts.begin(), verts.end());
    Vec2 c = polygonCentroid(verts);
    double inertia = polygonInertia(verts, density);
    double area = std::fabs(signedArea(verts));
    for (auto& v : verts) v -= c; // body origin becomes the centroid

    Body b;
    b.parts = earClip(verts);
    b.pos = pos;
    b.isStatic = isStatic;
    if (!isStatic) {
        double m = density * area;
        b.invMass = 1.0 / m;
        b.invI = 1.0 / inertia;
    }
    return b;
}

bool Body::contains(const Vec2& worldPt) const {
    if (isCircle) return (worldPt - pos).len2() <= radius * radius;
    Vec2 p = toLocal(worldPt);
    for (const auto& part : parts) {
        bool inside = true;
        for (size_t i = 0; i < part.size(); ++i) {
            Vec2 a = part[i], b = part[(i + 1) % part.size()];
            if (cross(b - a, p - a) < 0) { inside = false; break; }
        }
        if (inside) return true;
    }
    return false;
}

// ---------- PivotJoint ----------

std::unique_ptr<PivotJoint> PivotJoint::create(Body& a, Body& b, Vec2 worldPoint) {
    auto j = std::make_unique<PivotJoint>();
    j->a = &a;
    j->b = &b;
    j->anchorA = a.toLocal(worldPoint);
    j->anchorB = b.toLocal(worldPoint);
    return j;
}

void PivotJoint::solve() {
    Vec2 ra = anchorA.rotated(a->angle);
    Vec2 rb = anchorB.rotated(b->angle);
    Vec2 vrel = b->pointVel(rb) - a->pointVel(ra);

    double k11 = a->invMass + b->invMass + a->invI * ra.y * ra.y + b->invI * rb.y * rb.y;
    double k12 = -a->invI * ra.x * ra.y - b->invI * rb.x * rb.y;
    double k22 = a->invMass + b->invMass + a->invI * ra.x * ra.x + b->invI * rb.x * rb.x;
    double det = k11 * k22 - k12 * k12;
    if (std::fabs(det) < 1e-12) return;

    // impulse increment that zeroes the relative anchor velocity;
    // Gauss-Seidel across iterations converges to the joint constraint.
    Vec2 dP{
        -(k22 * vrel.x - k12 * vrel.y) / det,
        -(-k12 * vrel.x + k11 * vrel.y) / det,
    };
    b->vel += dP * b->invMass;
    b->angVel += b->invI * cross(rb, dP);
    a->vel -= dP * a->invMass;
    a->angVel -= a->invI * cross(ra, dP);
}

// ---------- World ----------

Body& World::addBody(Body body) {
    body.id = nextId++;
    bodies_.push_back(std::make_unique<Body>(std::move(body)));
    return *bodies_.back();
}

void World::grab(Vec2 worldPt) {
    release();
    for (auto it = bodies_.rbegin(); it != bodies_.rend(); ++it) {
        Body* b = it->get();
        if (!b->isStatic && b->contains(worldPt)) {
            mouseBody = b;
            mouseGrabLocal = b->toLocal(worldPt);
            mouseTarget = worldPt;
            break;
        }
    }
}

void World::dragTo(Vec2 worldPt) {
    if (mouseBody) mouseTarget = worldPt;
}

void World::release() { mouseBody = nullptr; }

void World::solveMouse() {
    if (!mouseBody) return;
    const double beta = 12.0;
    Vec2 r = mouseGrabLocal.rotated(mouseBody->angle);
    Vec2 anchor = mouseBody->pos + r;
    Vec2 vp = mouseBody->pointVel(r);

    Vec2 target = (mouseTarget - anchor) * beta;
    double tl = target.len();
    if (tl > kMaxMouseSpeed) target = target * (kMaxMouseSpeed / tl);

    Vec2 rhs = target - vp;
    double im = mouseBody->invMass, ii = mouseBody->invI;
    double k11 = im + ii * r.y * r.y;
    double k12 = -ii * r.x * r.y;
    double k22 = im + ii * r.x * r.x;
    double det = k11 * k22 - k12 * k12;
    if (det < 1e-12) return;

    Vec2 P{
        (k22 * rhs.x - k12 * rhs.y) / det,
        (-k12 * rhs.x + k11 * rhs.y) / det,
    };
    mouseBody->vel += P * im;
    mouseBody->angVel += ii * cross(r, P);
}

void World::buildManifolds() {
    manifolds.clear();
    size_t n = bodies_.size();
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            Body& A = *bodies_[i];
            Body& B = *bodies_[j];
            if (A.isStatic && B.isStatic) continue;
            std::vector<Manifold> ms;
            collidePair(A, B, ms);
            for (const Manifold& m : ms) {
                PairedManifold pm;
                pm.a = &A;
                pm.b = &B;
                pm.normal = m.normal;
                pm.n = m.n;
                for (int k = 0; k < m.n; ++k) {
                    pm.points[k] = m.points[k];
                    pm.separation[k] = m.separation[k];
                }
                manifolds.push_back(std::move(pm));
            }
        }
    }
}

void World::solveContact(PairedManifold& pm, double invDt) {
    Body& A = *pm.a;
    Body& B = *pm.b;
    if (A.invMass == 0 && B.invMass == 0) return;
    double mu = std::min(A.friction, B.friction);

    for (int k = 0; k < pm.n; ++k) {
        Vec2 rA = pm.points[k] - A.pos;
        Vec2 rB = pm.points[k] - B.pos;
        Vec2 n = pm.normal;
        Vec2 t = n.perp();

        // normal impulse
        Vec2 vp = B.pointVel(rB) - A.pointVel(rA);
        double vn = vp.dot(n);
        double pen = std::max(0.0, -(pm.separation[k] + kSlop));
        double target = kBaumgarte * invDt * pen;
        double rnA = cross(rA, n), rnB = cross(rB, n);
        double kn = A.invMass + B.invMass + A.invI * rnA * rnA + B.invI * rnB * rnB;
        double dP = (target - vn) / kn;
        double Pn0 = pm.pn[k];
        pm.pn[k] = std::max(Pn0 + dP, 0.0);
        dP = pm.pn[k] - Pn0;
        Vec2 impulseN = n * dP;
        B.vel += impulseN * B.invMass;
        B.angVel += B.invI * cross(rB, impulseN);
        A.vel -= impulseN * A.invMass;
        A.angVel -= A.invI * cross(rA, impulseN);

        // friction impulse
        vp = B.pointVel(rB) - A.pointVel(rA);
        double vt = vp.dot(t);
        double rtA = cross(rA, t), rtB = cross(rB, t);
        double kt = A.invMass + B.invMass + A.invI * rtA * rtA + B.invI * rtB * rtB;
        double dPt = -vt / kt;
        double maxPt = mu * pm.pn[k];
        double Pt0 = pm.pt[k];
        pm.pt[k] = std::clamp(Pt0 + dPt, -maxPt, maxPt);
        dPt = pm.pt[k] - Pt0;
        Vec2 impulseT = t * dPt;
        B.vel += impulseT * B.invMass;
        B.angVel += B.invI * cross(rB, impulseT);
        A.vel -= impulseT * A.invMass;
        A.angVel -= A.invI * cross(rA, impulseT);
    }
}

// Velocity-level joints drift positionally over time; project the anchor
// mismatch away once per step (translation only, mass-weighted).
void World::correctJointPositions() {
    const double beta = 0.2;
    for (auto& j : joints) {
        Vec2 ra = j->anchorA.rotated(j->a->angle);
        Vec2 rb = j->anchorB.rotated(j->b->angle);
        Vec2 e = (j->a->pos + ra) - (j->b->pos + rb);
        double imA = j->a->invMass, imB = j->b->invMass;
        double w = imA + imB;
        if (w <= 0) continue;
        Vec2 corr = e * (beta / w);
        j->a->pos -= corr * imA;
        j->b->pos += corr * imB;
    }
}

void World::step(double dt) {
    if (dt <= 0) return;
    for (auto& b : bodies_)
        if (!b->isStatic) b->vel.y += gravity.y * dt;

    buildManifolds();
    double invDt = 1.0 / dt;
    for (int it = 0; it < iterations; ++it) {
        for (auto& j : joints) j->solve();
        solveMouse();
        for (auto& pm : manifolds) solveContact(pm, invDt);
    }
    for (auto& b : bodies_) {
        if (b->isStatic) continue;
        b->pos += b->vel * dt;
        b->angle += b->angVel * dt;
    }
    correctJointPositions();
}