#pragma once
// Step 1 (Minh): the cryo-EM image shown behind the outlines while tracing.
// The image lies on the z = 0 plane of the scene, so pickWorldPoint() clicks land on it.
// Outline points are stored in image pixels (x right, y down, origin top-left),
// so they stay valid if the image is placed or zoomed differently.
#include "icVector.h"

class TraceImage
{
public:
	bool load(const char* path);  // call after the GL window exists
	bool loaded() const { return tex != 0; }
	int width() const { return w; }
	int height() const { return h; }

	// Center the image at (cx, cy); its longer side spans 2 * halfSize
	void place(double cx, double cy, double halfSize);

	icVector2 imageToWorld(const icVector2& px) const;
	icVector2 worldToImage(double wx, double wy) const;
	bool inside(const icVector2& px) const;

	// Size in world units of one image pixel (for drawing marks at a fixed pixel size)
	double worldPerPixel() const { return (w > 0) ? 2.0 * halfW / w : 1.0; }

	void draw() const;

private:
	unsigned int tex = 0;
	int w = 0, h = 0;
	double cx = 0.0, cy = 0.0, halfW = 1.0, halfH = 1.0;
};
