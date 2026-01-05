```markdown
# Angle Sensitive Pixel Design Code Package

This repository contains a set of MATLAB functions for constructing, optimizing, and visualizing
linked structure of nano-spheres for the design of angle sensitive pixel structures. This code package
allows for the design of single plane of incidence structures with linear angle sensitivity given 
specific pixel dimensions, nano-sphere dimensions, nano-sphere materials, and nano-sphere count.
---

## Example Workflow
1. **Initial structure and coarse optimization**:
	- Set parameters in "ASPOptim_Connect\ASPDesign_SinglePlane_SinglePixel.m" for desired structure specifications.
	- Perform parallel optimization based design processes using "ASPOptim_Connect\ASPDesign_SinglePlane_SinglePixel.m"

2. **Correct Structure Connectivity**:  
	- Brute force correction of particle gaps and overlaps using "ASPOptim_Connect\CorrectStructure.m
   ```
   newVars = CorrectStructure(vars, materials, Einc, eps_back, sub, N, ...);
   ```
3. **Fine tuning optimization**:  
	- Vary cost function weighting and run secondary optimization in "ASPOptim_Connect\ASPDesign_SinglePlane_SinglePixel.m"
	- Iterate between steps 2 and 3 until fully connected structure is reached with proper angle
	  sensitivity.

4. **Test with substrate effects**:  
	- Input structure parameters into "ASPOptim_withSubstrate\AJ_mainDDAwithSubPartOpt_fmincon.m"
	- Test for consistent results with added complex substrate effect calculation
---

## Dependencies
- MATLAB R2023 or later.
- Requires MATLAB Optimization Toolbox
- Requires MATLAB Parallel Processing Toolbox

---
## License


---
## Authors
- Kenneth Lang, Weilin Liu, and Euan Mcleod
```

This `README.md` gives a professional overview and includes usage notes plus an example workflow.  
