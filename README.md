# 3D renderer in C from scratch

This is a 3D renderer written in C without any 3D library. It uses SDL2 to make a window and handle events, and SDL2_image to load textures. Rendering is done by modifying a grid of pixels.

Features implemented:
- Read an .obj file. It only works with triangle faces (no quads). You can convert from quads to triangles with "models/poly to triangle.py".
- 3D projection
- Rasterization
- Textures
- Camera movement: Use ZQSD or WASD to move, SPACE or LSHIFT to go up or down, and the mouse to rotate.
- Camera clipping

## Build and run

```sh
cmake -S . -B build
cmake --build build --config Release
```

Find executable in `build` folder

## Model used
gba peach circuit by amogusstrikesback2 https://skfb.ly/oJQYQ

## Photos
![demo](demo.png)
