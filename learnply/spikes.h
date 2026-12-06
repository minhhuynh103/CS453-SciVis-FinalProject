#pragma once
// Step 5 (Husain): place spikes on the sphere / virion mesh.
// Paper: Section 4.2 (per-patch histogram), Section 5.1-5.2 (distance rule,
// normals for orientation, bounding-sphere collision checks).
#include "icVector.h"
#include <vector>

class Polyhedron;

struct Spike
{
	icVector3 pos;  // base of the spike on the surface
	icVector3 dir;  // unit direction, usually the surface normal
};

std::vector<Spike> placeOnSphere(int count, double radius, double minDist, unsigned seed);         // TODO
std::vector<Spike> placeOnMesh(Polyhedron* mesh, int count, double minDist, unsigned seed);       // TODO
void drawSpikes(const std::vector<Spike>& spikes, double length);                                 // TODO
