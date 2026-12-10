# Continuous Rotation and Shiver at ISIS FAQ

Recently we have moved to using events-based processing of continuously rotating single crystal data
for inelastic scattering at ISIS using [Mantid](https://www.mantidproject.org/).
This is a change from the previous workflow where the crystal was measured at a series of fixed angles
and the data processed into histograms (bins) in energy transfer before being combined into a single dataset
using [Horace](https://pace-neutrons.github.io/Horace/).

## Table of Contents

1. [How does continuous rotation work?](#how-does-continuous-rotation-work)
2. [What is the advantage of continuous rotation?](#what-is-the-advantage-of-continuous-rotation)
3. [What kind of errors can happen with continuous rotation?](#what-kind-of-errors-can-happen-with-continuous-rotation)
4. [How does event mode reduction work?](#how-does-event-mode-reduction-work)
5. [What is the advantage of event-based data processing?](#what-is-the-advantage-of-event-based-data-processing)
6. [How does histogramming and normalisation of the data in Shiver work?](#how-does-histogramming-and-normalisation-of-the-data-in-shiver-work)
7. [How does symmetrisation work in Shiver?](#how-does-symmetrisation-work-in-shiver)
8. [How do I handle non-orthogonal crystal axes?](#how-do-I-handle-non-orthogonal-crystal-axes)
9. [How does smoothing in Shiver work?](#how-does-smoothing-in-shiver-work)
10. [How do I script plotting in Shiver?](#how-do-I-script-plotting-in-shiver)

## How does continuous rotation work?

The continuous rotation of the crystal is implemented as a background thread using [genie-python](https://github.com/ISISComputingGroup/genie)
within the [IBEX](https://isiscomputinggroup.github.io/ibex_user_manual/) instrument control program based in the EPICS framework.
The continuous rotation functionality leverages the ability of the McLennan motor controller to _jog_ a motor - move it continuously
in one direction at a slow speed (set at 0.1 degree per second by default) until told otherwise.

When the user runs `inst.start_rotation(start_angle, stop_angle)` a new thread is started which runs a continuous loop.
First the thread tells the motor controller to jog in the forward direction (`JOGF`). It then performs a series of checks:

* Whether the current motor angle is outside the limits set by `start_angle` and `stop_angle`.
* Whether the `stop_flag` has been set.
* Whether the _run state_ is not `RUNNING` (e.g. `PAUSE` or `WAITING`).

These checks happen continuously with a two second delay between each loop to ensure the server is not saturated.

If the motor position is outside the angle limits, the thread stops the motor and changes direction (e.g. reverse jogs `JOGR`).

If the user wants to stop the rotation, they run `inst.stop_rotation()` which sets the `stop_flag` -
when the thread detects this flag has been set it stops the motor and breaks from the continuous loop.

If the _run state_ is not `RUNNING` (e.g. if the run has been paused for a He fill, or is in waiting when the beam is off)
the thread will stop the rotation, and will then wait until the _run state_ is `RUNNING` again to resume rotation.

## What is the advantage of continuous rotation?

The main advantage is that data over a full desired angular range can be acquired in a short time
(at the default 0.1 degree per second rotation speed, a 180 degree scan is completed in 30 minutes).
Subsequent rotations over the same range of angles then build up statistics to be comparable to the old fixed-angle workflow.
These extra rotations do not cost memory, disk space or processing power because the events accumulated in them are simply
concatenated.

In contrast for a fixed-angle workflow each angle is a separate run and while these runs can be made short and runs at the
same angle can be summed together, there is a time overhead to processing the run from the DAE (of around 10-30s).
Thus, in order to minimize this overhead usually runs of at least 5 minutes are used in fixed-angle mode,
which would thus take at least 15 hours to cover a 180 degree rotation.
In addition, each data file requires a minimum amount of metadata (around 8-20MB depending on instrument) in disk storage
so for very short runs the neutron events data can be significantly less than the metadata. 
Finally, because of the metadata each data file has, which each need to be processed when the file is loaded,
processing multiple short runs also requires more processing power and time than a single long run.

## What kind of errors can happen with continuous rotation?

In general most failures of the continuous rotation is hardware related: if the sample is a little loose on the stick or is
large and can get snag on something in the cryostat it may lose position as it is rotated. In the continuous rotation the motor
applies less torque than it does when starting a rotation for a normal move, and no back-lash correction is applied.
This issue is also compounded by the usual rotation stages on excitations spectrometers having no absolute encoders but rather
relying on step-counting to determine the rotation angle. If the sample slips continuously then the data is unfortunately
unusable because the rotation angle cannot be reliably determined. However, if the sample only slips at a particular position
then this could be recovered by extracting the "good" data between these slips and applying different zero-angle ($`\psi_0`$)
offsets to the different "good" data sections.

Related to these are when there are communication problems between the rotation state, its motor controller and the instrument
control computer. Because we use a thread which continuously polls the rotation angle, if it receives the wrong angle (usually
a `0`) it can behave unexpectedly by reversing the rotation sense before the end of a scan or continuing pass the angular limits.
Communication issues can also cause the sample to rotated continuously in one direction for many cycles and this could cause
cables to become twisted which could break the cables or cause additional torque on the rotation stage causing it to lose steps
(and hence position similar to the above where the sample is loose or stuck).

Finally the control thread could also error if it receives an error when it tries to read the motor angle or _run state_ due to
some other problem. Because it is a background thread, this error message will not appear in the console the user sees, the thread
will die due to the error and the rotation will continue without stopping or reversing direction.

## How does event mode reduction work?

A neutron event is a data structure which contains the time of arrival and detector identifier of a neutron detection event. 
In practice the time of arrival is stored as two separate data fields: the neutron time-of-flight with respect to the time ($`t_0`$)
of the proton pulse, and the time of the proton pulse itself.

ISIS instruments have had the option to record neutron events since AE2 and excitations spectrometers switched to using
event mode data collection around 2015.
(The alternative is for users to specify a set of time bin boundaries to which data is binned, which is called histogram-mode).

However, until very recently although we use event _data collection_ when we process the data, we histogram the events into
bins in energy transfer for subsequent conversion from detector position to momentum transfer (using Horace).
Now (since Mantid version 7), we have the option to perform this coordinate transformation within Mantid for each neutron event.
This is done within a C++ function in Mantid which loops through every event in a data file, looks up the value of a user
specified motor _block_ at the time of the proton pulse recorded in the event and uses this angle to compute a UB matrix for
that event. It then applies this transformation for each event and stores the resulting transformed event (which now have
coordinates of $`(h,k,l,\omega)`$ rather than (`detector_id`, `tof`, `pulse_time`) as a list in an `MDEventWorkspace`.
The reduction routine saves this workspace as an `_MDE.nxs` file which is then loaded into the [Shiver](https://neutrons.github.io/Shiver/) GUI.

## What is the advantage of event-based data processing?

Event-based data processing and collection is particularly advantageous for inelastic neutron spectrometers because
inelastic scattering is intrinsically weak such that most non-elastic energy bins will have zero counts
(roughly 60-90% depending on counting time and how strongly scattering the sample is).
Whilst these zero counts can be compressed, the ISIS raw data files are not compressed - and hence measuring in histogram-mode
on inelastic spectrometers typically produces datafiles many times larger than event-mode files.

Ignoring these zero signals in the data processing also means that much less memory is required such that usually processing a full
crystal rotation scan is possible entirely in memory. This naturally gives a large speed up to the processing compared to handling
histogram data (which usually requires temporary files on disk) because of the much faster read/write times of RAM vs hard disks.

The disadvantage of ignoring the zero signals is that they must be computed when the data is binned for display.
On small workstations with few cores but fast solid state drives this results in _cuts_ taking significantly longer for events-based processing.
However we found that on cloud virtual machines that we encourage users to use, which have many cores (>30) but slow shared network
storage that the time taken to make a _cut_ is approximately equivalent between the two workflows.

## How does histogramming and normalisation of the data in Shiver work?

This is described in more detail by [Savici et al., J. Appl. Cryst 55 1514 (2022)](https://doi.org/10.1107/S1600576722009645).
In short, in order to compute where the zero signals which have been discarded in the processing above are, the `MDNorm` algorithm
computes the intersection of a detector trajectory for a given detector pixel and crystal rotation angle with a desired bin.
The length of the detector trajectory within this bin is used as a normalisation factor.
The algorithm used is the following:

For each angle at which the sample was measured:

1. Compute the integrated proton current at this angle.
2. For each detector pixel:
   1. Apply the UB matrix to find the direction (in reciprocal space) of the incident and scattered neutron ray ($`q_{in}`$ and $`q_{out}`$).
   2. From the energy transfer range of the data, calculate the minimum and maximum $`k_f`$ attainable (assuming $`k_i`$ / $`E_i`$ is fixed).
   3. From the calculated minimum/maximum $`k_f`$ values compute the extremal values of the components of $`q_{in}`$ and $`q_{out}`$.
      That is, compute $`q^{\alpha}_{min} = q^{\alpha}_{in} * k_i - q^{\alpha}_{out} * k_f^{min}`$ and similarly for $`k_f^{max}`$, where
      $`\alpha = x, y, z`$ or $`\alpha = H, K, L`$ depending on whether the input workspace uses the `Q_sample` or `HKL` frame.
   4. For each direction $`\alpha`$, loop over each bin in this direction:
      1. Check that this bin lies within the range $`[q^{\alpha}_{min}, q^{\alpha}_{max}]`$.
      2. If so compute the point point $`q^{\alpha} \mathbf{\bar{f}}`$ where the scaling vector 
         $`\bar{f}^{\beta} = \frac{q^{\beta}_{max}-q^{\beta}_{min}}{q^{\alpha}_{max}-q^{\alpha}_{min}} (q^{\alpha} - q^{\alpha}_{min}) + q^{\beta}_{min}`$.
      3. If this point lies within the minimum/maximum limits in the other directions ($`\beta`$) then add it to a list of intersections.
   5. Sort the list of intersections by the energy transfer.
   6. For each intersection in the ordered list, starting from the second intersection:
      1. Compute the distance to the energy transfer value of the previous intersection.
      2. Optionally apply a (symmetry) transformation to the coordinate of the intersection.
      3. If this coordinate is outside the range of bins asked by the user continue the loop.
      4. Find the histogram bin corresponding to the coordinate of the intersection (or the transformed coordinate).
      5. Add the distance from step 2.vi.a. multiplied by the integrated proton current in step 1. to the normalisation factor for this bin.

The computation in step 2.iv. is given by equation (15) in Savici et al.
This algorithm implicitly assumes a rectilinear grid of bins (giving a cuboid voxel shape).
Note that because we can use either the `Q_sample` or `HKL` that this **does not imply an orthogonal set of axes**,
only that within a given axes the bins are always axis-aligned.

Before computing the normalizations above (steps between 30% completion and 90% completion), `MDNorm` transforms the coordinates of the 
input `MDEventWorkspace` according to the user given _projection_ and then uses the `BinMD` algorithm to sum events which falls within a bin.
Finally, it returns the factor `<binned_data> / <computed_normalization>`.

Note that the above algorithm loops through each angle, as it was designed for fixed-angle measurements.
For continuous rotation data, we _approximate this by running the normalization calculation in steps of 0.25 degree_,
binning (integrating) the proton current over this angular range for step 1.
Note that we do not bin the events in angle but use the angle at the proton pulse time which is accurate to 0.1 degree as
the angles are logged at one point per second.

In principle it should be possible to compute an intersection surface through each output histogram bin (under the simplifying assumptions
that i) the surface is planar and ii) the change of integrated proton current over the surface is linear) to use as the normalisation factor for 
a range of angles, which should result in faster computation but this has not (yet!) been implemented.

## How does symmetrisation work in Shiver?

`MDNorm` can optionally take either a point group string, space group string or a list of symmetry generators.

* Point group strings must be given using the Hermann-Mauguin notation (e.g. `-4m2`) **without spaces** and not the Schoenflies notation (e.g. $`D_{2d}`$).
* Space group strings must be given using the international short form **with spaces between symbols** (e.g. `P 63 m c`).
* The symmetry generators must be given in `xyz` notation, (e.g. `-x,y,-z+1/2; -x,-y,-z`).

The algorithm then applies the set of generators to the data and for each set runs the normal binning and normalization algorithm, averaging the results.
For example, if you specified the spacegroup `P 3` there are three generators corresponding to a rotation of 120 degrees about the origin.
`MDNorm` will run the binning and normalization algorithm three times, first for the data as it is, then for the data rotated by 120 degrees,
and finally for the data rotated by 240 degrees. It will then sum all three set of data together and scale the result by one third.

## How do I handle non-orthogonal crystal axes?

There is a button which looks like three lines at 120 degrees in the **SliceViewer** window which will switch between "orthogonal" (axis-aligned)
and "non-orthogonal" view by applying a transformation to the axes and image.

## How does smoothing in Shiver work?

Shiver uses the Mantid [SmoothMD](https://docs.mantidproject.org/nightly/algorithms/SmoothMD-v1.html) algorithm under-the-hood.
The value in the `Smoothing` box is the FWHM **in number of input steps** (e.g. a value of `1` is a FWHM of one step specified in the dimensions `Step Size` block)
of a Gaussian function which is convoluted with the data. The convolution is computed directly without using a Fourier transform: 

1. For each bin $i$ in the data:
   1. Determine a neighbourhood region from the input FWHM.
   2. For each bin $j$ in the neighbourhood compute the product of the value of bin $i$ with the 
       value of the n-dimensional Gaussian at the position of bin $j$.
   3. Add this value to the output bin $j$.

## How do I script plotting in Shiver?

Shiver does not have a script generator from the plot unlike MSlice. You can instead use the history of one of the output `MDHistoWorkspace`s
or directly use the algorithm which the GUI uses under the hood. The main algorithm is [MDNorm](https://docs.mantidproject.org/nightly/algorithms/MDNorm-v1.html).
Shiver in addition has another algorithm `MakeSlice` which wraps `MDNorm` and handles the smoothing. If you need to use smoothing you must use `MakeSlice`.

`MakeSlice` is available in the Mantid Workbench if you have started the Shiver GUI. Alternatively for full scripted behaviour it can be activated using:

```python
import shiver.models.makeslice
from mantid.simpleapi import *
```

Note that the `shiver.models.makeslice` import **must** be done before importing all from `mantid.simpleapi`.
