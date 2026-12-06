#include "shape_model.h"

void ShapeModel::build(const std::vector<std::vector<icVector2>>& aligned, int numAngles)
{
	// TODO: add rotated-by-pi and x-flipped copies, cast a ray at each angle,
	//       intersect every outline, store mean / std / min / max of the radius
}

std::vector<icVector2> ShapeModel::sample(unsigned seed) const
{
	// TODO: rejection-sample a radius per angle from the truncated normal,
	//       then smooth with Catmull-Rom
	return {};
}
