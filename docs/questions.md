# Questions

Questions that test understanding of the model, from the physics to the results. The numbering is used by
docs/LEARN.md. The author's own answers are kept privately.

## The physics

1. Derive the 1D shallow-water equations from conservation of mass and momentum. What assumptions do they make?
2. When are the shallow-water equations a poor model of a real flood?
3. What does Manning's n represent physically, and why does friction grow as the water gets shallower?
4. Why does the semi-implicit friction update never reverse the flow, whatever the time step?

## The numerics

5. Why finite volumes for this problem, rather than finite differences?
6. What is a Riemann problem, and what does the HLL flux approximate? What does it throw away?
7. How did you estimate the wave speeds S_L and S_R? Why is the speed of a front on a dry bed u + 2 sqrt(g h)?
8. What does "well-balanced" mean? Show, line by line, why your scheme keeps a lake at rest still.
9. In the hydrostatic reconstruction, why is the face bed the maximum of the two beds, and what are the two pressure
   corrections for?
10. How do you choose the time step? Why did you use the wave speeds at faces rather than |u| + sqrt(g h) at cells?
    What goes wrong with an isolated wet cell?
11. Why is the 2D Courant number half the 1D one?
12. How does your model handle cells that go from dry to wet and back? Why does it conserve mass exactly anyway?
13. What convergence order did you measure, and why is it lower with a shock or a dry front? Why does the Ritter front
    lag behind the exact one?
14. Your C++ and Python solvers agree bitwise. Why is that possible, and what would break it (think: compiler
    flags, maths libraries, summation order, fused multiply-add)?

## Boundary conditions

15. Why did a zero-gradient outflow fail your uniform-flow test, and what does the normal-depth condition do instead?
    What is a backwater length?
16. How do you make the inflow volume exact, and why does the critical-depth floor matter?

## Performance and code

17. How does OpenMP parallelise your update? Which race conditions could occur, and how did you avoid them?
18. How is the global time step computed in parallel, given MSVC's OpenMP 2.0 has no max-reduction?
19. Why are your results identical on 1, 2, 4 and 8 threads?
20. What limits your scaling beyond a few threads on this laptop (think: memory bandwidth, fast and slow cores, static
    versus dynamic scheduling)?
21. How do you know your C++ gives the same answers as your Python?
22. Long runs checkpoint and resume. Why does a resumed run take exactly the same time steps as an uninterrupted one?

## Satellite data

23. Why does open water look dark to a radar, and when does flooded land look bright instead?
24. What is speckle, and what did you do about it?
25. Sentinel-1 GRD images are projected onto a reference height. Why does that shift hills and valleys, and how did your
    terrain correction fix it? How did you measure that it worked?
26. How does Otsu's method pick a threshold? When would it fail?
27. What is the "waterline" method, and why is it a measurement of water level?

## The real case

28. Where does your discharge come from, and how uncertain is it? Why did finding the right river reach take a search?
29. Why did the burned channel need to be a connected network, and how did you build it?
30. Your first runs flooded too much. Walk through how you found the cause: what did each test rule out?
31. Why is the river bed an inverse problem, and how did you solve it? Is the solution unique?
32. What is Manning's n? How did you calibrate roughness, and is it identifiable from one flood image?
    What is equifinality?
33. Why use CSI and not plain accuracy?
34. Which dates did you calibrate on and which did you keep for validation, and why does that matter?
35. Where is your flood map wrong, and why?
36. What would you do with more time or more data?

## Machine learning (January)

37. What would a neural surrogate learn, what would it be trained on, and how would you know it is trustworthy outside
    its training data?
