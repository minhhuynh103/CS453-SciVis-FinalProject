#include "trace_view.h"
#include "GL/freeglut.h"
#include "stb_image.h"  // implementation is compiled in ibfv.cpp
#include <iostream>

bool TraceImage::load(const char* path)
{
	int channels = 0;
	stbi_set_flip_vertically_on_load(false);  // row 0 = top of the image
	unsigned char* data = stbi_load(path, &w, &h, &channels, 4);
	if (!data)
	{
		std::cerr << "Could not load trace image: " << path << std::endl;
		w = h = 0;
		return false;
	}

	if (tex)  // replacing an earlier image
	{
		GLuint old = tex;
		glDeleteTextures(1, &old);
		tex = 0;
	}

	GLuint id = 0;
	glGenTextures(1, &id);
	glBindTexture(GL_TEXTURE_2D, id);
	glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP);
	glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, w, h, 0, GL_RGBA, GL_UNSIGNED_BYTE, data);
	glBindTexture(GL_TEXTURE_2D, 0);
	stbi_image_free(data);

	tex = id;
	std::cout << "Trace image: " << path << " (" << w << " x " << h << " px)" << std::endl;
	return true;
}

void TraceImage::place(double centerX, double centerY, double halfSize)
{
	cx = centerX;
	cy = centerY;
	if (w >= h)
	{
		halfW = halfSize;
		halfH = halfSize * h / (double)w;
	}
	else
	{
		halfH = halfSize;
		halfW = halfSize * w / (double)h;
	}
}

icVector2 TraceImage::imageToWorld(const icVector2& px) const
{
	return icVector2(cx + (px.x / w - 0.5) * 2.0 * halfW,
		cy + (0.5 - px.y / h) * 2.0 * halfH);
}

icVector2 TraceImage::worldToImage(double wx, double wy) const
{
	return icVector2(((wx - cx) / (2.0 * halfW) + 0.5) * w,
		(0.5 - (wy - cy) / (2.0 * halfH)) * h);
}

bool TraceImage::inside(const icVector2& px) const
{
	return px.x >= 0 && px.y >= 0 && px.x < w && px.y < h;
}

void TraceImage::draw() const
{
	if (!tex) return;

	glPushAttrib(GL_ENABLE_BIT | GL_TEXTURE_BIT | GL_CURRENT_BIT | GL_DEPTH_BUFFER_BIT);
	glDisable(GL_LIGHTING);
	glDisable(GL_DEPTH_TEST);
	glDepthMask(GL_FALSE);
	glEnable(GL_TEXTURE_2D);
	glBindTexture(GL_TEXTURE_2D, tex);
	glTexEnvi(GL_TEXTURE_ENV, GL_TEXTURE_ENV_MODE, GL_REPLACE);

	glColor3f(1, 1, 1);
	glBegin(GL_QUADS);
	glTexCoord2f(0, 0); glVertex3d(cx - halfW, cy + halfH, 0);  // top-left
	glTexCoord2f(1, 0); glVertex3d(cx + halfW, cy + halfH, 0);  // top-right
	glTexCoord2f(1, 1); glVertex3d(cx + halfW, cy - halfH, 0);  // bottom-right
	glTexCoord2f(0, 1); glVertex3d(cx - halfW, cy - halfH, 0);  // bottom-left
	glEnd();

	glBindTexture(GL_TEXTURE_2D, 0);
	glPopAttrib();
}
