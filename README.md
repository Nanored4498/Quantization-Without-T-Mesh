# T-meshless Quantization

This is a C++ implementation of the T-meshless Quantization paper. The program takes as input a seamless map in wavefront obj format and compute a quantization of the map. Different output can be generated. The matrix $D$ as described in the paper can be outputted in txt format with one line per matrix row. The integer grid map $U^-$ can be outputted either on the decimated mesh $\mathcal M^-$ or imprinted in the input mesh $\mathcal M$. The imprinting algorithm does not produce a fully connected mesh and may have some BUGs. This is a purely visualization feature giving a better visualization of the integer grid maps as decimated meshes can be confusing.

This implementation does not contain any solver to compute $U^\text{grid}$, but ouputing the matrix $D$ and the map $U^-$ without imprinting allows for computing $U^\text{grid}$ with an external solver.

## Requirements

* A ![C++17](https://camo.githubusercontent.com/f6214f517f9a411ceb0a232746fc26dcefeaf7161239126ef7db4135b19fcd4d/68747470733a2f2f696d672e736869656c64732e696f2f62616467652f432b2b2d31372d626c75652e7376673f7374796c653d666c6174) compiler
* The [cmake](http://www.cmake.org/) build system (>= 3.5.1)

## Compile and run

```bash
mkdir build
cd build
cmake ..
make -j
./Quantization -h
```
This will print the help of the programm.

If you want to output what is required to compute $U^\text{grid}$, you can use:
```bash
./Quantization -d D.txt -o U_decimated.obj seamless_map.obj
```
The meshes in supplementals have been computed using:
```bash
./Quantization -s a -i -o U_decimated.obj seamless_map.obj
```
for the integer grid map using a resolution of the input mesh. To produce coarse maps we used: 
```bash
./Quantization -s a -c -i -o U_decimated.obj seamless_map.obj
```