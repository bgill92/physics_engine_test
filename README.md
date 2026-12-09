# 2D Physics Engine (C++ / SDL2)

Hand-written impulse-based 2D rigid body engine. No physics dependencies —
collision detection, solver, and joints are all in `src/`.

## Features

- **Shapes**: circles, convex polygons, concave polygons (auto-decomposed
  into convex parts via ear clipping).
- **Collision**: SAT + reference/incident edge clipping for polygons,
  exact circle tests; sequential-impulse solver with friction and
  Baumgarte position correction.
- **Constraints**: pivot (pin) joints — single pendulum, double pendulum,
  or chain any number of links. Per-step position projection keeps links
  from stretching.
- **Mouse**: click any dynamic shape and drag it; joints and stacks react.

## Usage (pixi)

```sh
pixi run build   # compile engine + demo
pixi run test    # engine test suite (no window needed)
pixi run run     # build + launch demo window
```

Demo scene: box stack, ramp, circles, a concave L-shape, a single pendulum
and a double pendulum. Drag with the left mouse button, ESC or window close
to quit.

## Layout

- `src/physics.hpp` / `src/physics.cpp` — engine (no SDL dependency)
- `src/main.cpp` — SDL2 demo window, rendering, input
- `src/test_physics.cpp` — assert-based tests (resting, momentum,
  pendulums, stacking, concave decomposition)

## Extending

New joints: copy `PivotJoint` — implement `solve()` (velocity constraint)
and add it to `World::joints`. The solver loop in `World::step` calls all
joints each iteration.# physics_engine_test
# physics_engine_test
