#include "ibfv.h"
#include <string.h>
#include <cmath>
#define STB_IMAGE_IMPLEMENTATION
#include "stb_image.h"
#define STB_IMAGE_WRITE_IMPLEMENTATION
#include "stb_image_write.h"

// Image Based Flow Visualization (Van Wijk 2002)
//https://www.win.tue.nl/~vanwijk/ibfv/

IBFV::IBFV(Polyhedron* p, int w, int h, char* image_path)
{

	poly = p;
	pixels = NULL;

	// call without image - random black/white noise
	if (image_path == NULL) {
		initIBFV(w, h);
	}
	else {
		initIBFV(w, h, image_path);
	}
}

IBFV::~IBFV()
{
	poly = NULL;
	freepixels();
}

void IBFV::freepixels()
{
	free(pixels);
	pixels = NULL;
}


// use an image as the IBFV noise
void IBFV::initIBFV(int w, int h, char* image_path)
{
	int im_width, im_height, im_chans;

	stbi_set_flip_vertically_on_load(true);
	unsigned char* image = stbi_load(image_path, &im_width, &im_height, &im_chans, 4);

	if (!image) {
		std::cerr << "IBFV: could not load image '" << image_path << "' ("
			<< stbi_failure_reason() << "); falling back to random noise" << std::endl;
		initIBFV(w, h);
		return;
	}

	width = w;
	height = h;

	// resize the image to the window
	std::vector<unsigned char> rgba((size_t)width * height * 4);
	for (int y = 0; y < height; y++) {
		int sy0 = (int)((long long)y * im_height / height);
		int sy1 = std::max(sy0 + 1, (int)((long long)(y + 1) * im_height / height));
		for (int x = 0; x < width; x++) {
			int sx0 = (int)((long long)x * im_width / width);
			int sx1 = std::max(sx0 + 1, (int)((long long)(x + 1) * im_width / width));
			unsigned int acc[3] = { 0, 0, 0 };
			int n = 0;
			for (int sy = sy0; sy < sy1 && sy < im_height; sy++)
				for (int sx = sx0; sx < sx1 && sx < im_width; sx++) {
					const unsigned char* p = image + ((size_t)sy * im_width + sx) * 4;
					acc[0] += p[0]; acc[1] += p[1]; acc[2] += p[2];
					n++;
				}
			unsigned char* d = &rgba[((size_t)y * width + x) * 4];
			for (int c = 0; c < 3; c++)
				d[c] = (unsigned char)(n ? acc[c] / n : 255);
			d[3] = (unsigned char)alpha;
		}
	}
	stbi_image_free(image);

	pixels = (unsigned char*)malloc(sizeof(unsigned char) * width * height * 3);
	for (size_t i = 0; i < (size_t)width * height; i++) {
		pixels[i * 3 + 0] = rgba[i * 4 + 0];
		pixels[i * 3 + 1] = rgba[i * 4 + 1];
		pixels[i * 3 + 2] = rgba[i * 4 + 2];
	}

	tmax = 1.0f;
	dmax = scale / width;

	glPixelStorei(GL_UNPACK_ALIGNMENT, 1);   // tightly packed rows, any width
	glNewList(1, GL_COMPILE);
	glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, width, height, 0, GL_RGBA, GL_UNSIGNED_BYTE, rgba.data());
	glEndList();

	std::cout << "IBFV: using '" << image_path << "' (" << im_width << "x" << im_height
		<< ") as noise, resampled to " << width << "x" << height << std::endl;
}

float IBFV::getXYVal(int x, int y, int width, std::vector<float>& vec) {
	return vec[y * width + x];
};


// Sobel edge field of an image
void IBFV::readSobelImage(char* sobel_img_path) {

	useSobel = false;

	if (sobel_img_path == NULL) {
		std::cerr << "Sobel: no image given (pass one as the 2nd command-line argument)" << std::endl;
		return;
	}

	int im_chans;

	stbi_set_flip_vertically_on_load(true);
	unsigned char* image = stbi_load(sobel_img_path, &sobel_img_width, &sobel_img_height, &im_chans, 3);

	if (!image) {
		std::cerr << "Sobel: could not load image '" << sobel_img_path << "' ("
			<< stbi_failure_reason() << ")" << std::endl;
		return;
	}

	const int W = sobel_img_width;
	const int H = sobel_img_height;

	// grayscale
	std::vector<float> gray((size_t)W * H);
	for (int y = 0; y < H; y++) {
		for (int x = 0; x < W; x++) {
			size_t i = ((size_t)y * W + x) * 3;
			gray[(size_t)y * W + x] = (0.299f * image[i] + 0.587f * image[i + 1] + 0.114f * image[i + 2]) / 255.0f;
		}
	}
	stbi_image_free(image);

	auto I = [&](int x, int y) {
		x = std::max(0, std::min(x, W - 1));
		y = std::max(0, std::min(y, H - 1));
		return getXYVal(x, y, W, gray);
	};

	edgeFlow.assign((size_t)W * H, icVector2(0.0, 0.0));
	float maxMag = 0.0f;

	for (int y = 0; y < H; y++) {
		for (int x = 0; x < W; x++) {

			float gx = (I(x + 1, y - 1) + 2.0f * I(x + 1, y) + I(x + 1, y + 1))
				- (I(x - 1, y - 1) + 2.0f * I(x - 1, y) + I(x - 1, y + 1));

			float gy = (I(x - 1, y + 1) + 2.0f * I(x, y + 1) + I(x + 1, y + 1))
				- (I(x - 1, y - 1) + 2.0f * I(x, y - 1) + I(x + 1, y - 1));

			edgeFlow[(size_t)y * W + x] = icVector2(gx, gy);
			maxMag = std::max(maxMag, std::sqrt(gx * gx + gy * gy));
		}
	}

	gridFlowRes = -1;
	useSobel = (maxMag > 0.0f);

	std::cout << "Sobel: " << sobel_img_path << " (" << W << "x" << H << "), max |grad| = " << maxMag
		<< (useSobel ? "" : "  -> image is constant, no edge field") << std::endl;
}


// resample the edge field onto the screen grid
void IBFV::buildGridFlow()
{
	const int G = std::max(2, sobelGridRes);
	const int W = sobel_img_width;
	const int H = sobel_img_height;

	gridFlow.assign((size_t)(G + 1) * (G + 1), icVector2(0.0, 0.0));
	std::vector<double> mags(gridFlow.size(), 0.0);
	double maxMag = 0.0;

	const double hx = 0.5 * (double)W / G;
	const double hy = 0.5 * (double)H / G;

	for (int j = 0; j <= G; j++) {
		double cy = (double)j / G * (H - 1);
		int y0 = std::max(0, (int)std::floor(cy - hy)), y1 = std::min(H - 1, (int)std::ceil(cy + hy));
		for (int i = 0; i <= G; i++) {
			double cx = (double)i / G * (W - 1);
			int x0 = std::max(0, (int)std::floor(cx - hx)), x1 = std::min(W - 1, (int)std::ceil(cx + hx));
			double sx = 0, sy = 0;
			int n = 0;
			for (int y = y0; y <= y1; y++)
				for (int x = x0; x <= x1; x++) {
					const icVector2& g = edgeFlow[(size_t)y * W + x];
					sx += g.x; sy += g.y; n++;
				}
			icVector2 g(sx / n, sy / n);
			size_t k = (size_t)j * (G + 1) + i;
			gridFlow[k] = g;
			mags[k] = length(g);
			maxMag = std::max(maxMag, mags[k]);
		}
	}

	size_t kept = 0;
	for (size_t k = 0; k < gridFlow.size(); k++) {
		if (maxMag == 0.0 || mags[k] < sobelThreshold * maxMag) {
			gridFlow[k] = icVector2(0.0, 0.0);
		}
		else {
			normalize(gridFlow[k]);
			kept++;
		}
	}

	gridFlowRes = sobelGridRes;
	gridFlowThreshold = sobelThreshold;

	std::cout << "Sobel: edge field on " << G << "x" << G << " grid, "
		<< (100.0 * kept / gridFlow.size()) << "% of vertices above threshold "
		<< sobelThreshold << " (" << (sobelTangent ? "along edges" : "across edges / gradient") << ")" << std::endl;
}


// screen-space grid, optionally advected by the edge field
void IBFV::drawScreenGrid(bool advect)
{
	// no depth test, otherwise the noise blend is rejected
	const GLboolean depthWasOn = glIsEnabled(GL_DEPTH_TEST);
	glDisable(GL_DEPTH_TEST);

	glMatrixMode(GL_PROJECTION);
	glPushMatrix();
	glLoadIdentity();

	glMatrixMode(GL_MODELVIEW);
	glPushMatrix();
	glLoadIdentity();

	glTranslatef(-1.0, -1.0, 0.0);
	glScalef(2.0, 2.0, 1.0);

	if (!advect) {
		glBegin(GL_QUADS);
		glTexCoord2f(0, 0); glVertex2f(0, 0);
		glTexCoord2f(1, 0); glVertex2f(1, 0);
		glTexCoord2f(1, 1); glVertex2f(1, 1);
		glTexCoord2f(0, 1); glVertex2f(0, 1);
		glEnd();
	}
	else {
		if (gridFlowRes != sobelGridRes || gridFlowThreshold != sobelThreshold)
			buildGridFlow();

		const int G = gridFlowRes;
		for (int j = 0; j < G; j++) {
			glBegin(GL_QUAD_STRIP);
			for (int i = 0; i <= G; i++) {
				for (int k = j; k <= j + 1; k++) {
					float u = (float)i / G;
					float v = (float)k / G;

					icVector2 dir = gridFlow[(size_t)k * (G + 1) + i];
					if (sobelTangent)
						dir = icVector2(-dir.y, dir.x);

					glTexCoord2f(u - (float)(dir.x * dmax), v - (float)(dir.y * dmax));
					glVertex2f(u, v);
				}
			}
			glEnd();
		}
	}

	glMatrixMode(GL_MODELVIEW);
	glPopMatrix();

	glMatrixMode(GL_PROJECTION);
	glPopMatrix();

	glMatrixMode(GL_MODELVIEW);

	if (depthWasOn)
		glEnable(GL_DEPTH_TEST);
}


void IBFV::initIBFV(int w, int h)
{
	width = w;
	height = h;

	pixels = (unsigned char*)malloc(sizeof(unsigned char) * width * height * 3);
	memset(pixels, 255, sizeof(unsigned char) * width * height * 3);

	tmax = width / (scale * npn);
	dmax = scale / width;

	int lut[256];
	int phase[npn][npn];
	GLubyte pat[npn][npn][4];
	int i, j, k;

	for (i = 0; i < 256; i++) lut[i] = i < 127 ? 0 : 255;
	for (i = 0; i < npn; i++)
		for (j = 0; j < npn; j++) phase[i][j] = rand() % 256;

	for (i = 0; i < npn; i++)
	{
		for (j = 0; j < npn; j++)
		{
			pat[i][j][0] =
				pat[i][j][1] =
				pat[i][j][2] = lut[(phase[i][j]) % 255];
			pat[i][j][3] = alpha;
		}
	}

	//glBindTexture(GL_TEXTURE_2D, noiseTexId);
	glPixelStorei(GL_UNPACK_ALIGNMENT, 1);   // tightly packed rows, any width
	glNewList(1, GL_COMPILE);
	glTexImage2D(GL_TEXTURE_2D, 0, 4, npn, npn, 0, GL_RGBA, GL_UNSIGNED_BYTE, pat);
	glEndList();
}

void IBFV::drawIBFV()
{
	// RGB rows are width*3 bytes; the default 4-byte alignment would read/write past
	// the buffer whenever the window width is not a multiple of 4
	glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
	glPixelStorei(GL_PACK_ALIGNMENT, 1);

	glEnable(GL_POLYGON_OFFSET_FILL);
	glPolygonOffset(1., 2.);

	glEnable(GL_DEPTH_TEST);
	glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
	glShadeModel(GL_SMOOTH);

	glDisable(GL_LIGHTING);
	glDisable(GL_LIGHT0);
	glDisable(GL_LIGHT1);
	glDisable(GL_BLEND);

	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_REPEAT);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_REPEAT);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
	glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
	glTexEnvf(GL_TEXTURE_ENV, GL_TEXTURE_ENV_MODE, GL_REPLACE);

	glEnable(GL_TEXTURE_2D);
	glShadeModel(GL_FLAT);
	glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);

	glClearColor(0.5, 0.5, 0.5, 1.0);  // background for rendering color coding and lighting
	glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

	// draw the mesh using pixels and use vector field to advect texture coordinates
	glTexImage2D(GL_TEXTURE_2D, 0, GL_RGB, width, height, 0, GL_RGB, GL_UNSIGNED_BYTE, pixels);

	double modelview_matrix[16], projection_matrix[16];
	int viewport[4];
	glGetDoublev(GL_MODELVIEW_MATRIX, modelview_matrix);
	glGetDoublev(GL_PROJECTION_MATRIX, projection_matrix);
	glGetIntegerv(GL_VIEWPORT, viewport);

	if (useSobel) {
		drawScreenGrid(true);
	}
	else {
		for (int i = 0; i < poly->nquads; i++)
		{
			Quad* qtemp = poly->qlist[i];

			glBegin(GL_QUADS);
			for (int j = 0; j < 4; j++)
			{
				Vertex* vtemp = qtemp->verts[j];

				double tx, ty, dummy;
				gluProject((GLdouble)vtemp->x, (GLdouble)vtemp->y, (GLdouble)vtemp->z,
					modelview_matrix, projection_matrix, viewport, &tx, &ty, &dummy);

				tx = tx / width;
				ty = ty / height;

				icVector2 dp = icVector2(vtemp->vx, vtemp->vy);
				normalize(dp);
				dp *= dmax;

				float px = tx - dp.x;
				float py = ty - dp.y;

				glTexCoord2f(px, py);
				glVertex3d(vtemp->x, vtemp->y, vtemp->z);
			}
			glEnd();
		}
	}

	glEnable(GL_BLEND);

	// blend in noise pattern
	glMatrixMode(GL_PROJECTION);
	glPushMatrix();
	glLoadIdentity();

	glMatrixMode(GL_MODELVIEW);
	glPushMatrix();
	glLoadIdentity();

	glTranslatef(-1.0, -1.0, 0.0);
	glScalef(2.0, 2.0, 1.0);

	glCallList(1);

	glBegin(GL_QUAD_STRIP);

	glTexCoord2f(0.0, 0.0);  glVertex2f(0.0, 0.0);
	glTexCoord2f(0.0, tmax); glVertex2f(0.0, 1.0);
	glTexCoord2f(tmax, 0.0);  glVertex2f(1.0, 0.0);
	glTexCoord2f(tmax, tmax); glVertex2f(1.0, 1.0);
	glEnd();
	glDisable(GL_BLEND);

	glMatrixMode(GL_MODELVIEW);
	glPopMatrix();

	glMatrixMode(GL_PROJECTION);
	glPopMatrix();

	glMatrixMode(GL_MODELVIEW);

	glReadPixels(0, 0, width, height, GL_RGB, GL_UNSIGNED_BYTE, pixels);

	//
	// draw the mesh using pixels without advecting texture coords
	glClearColor(1.0, 1.0, 1.0, 1.0);  // background for rendering color coding and lighting
	glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
	glTexImage2D(GL_TEXTURE_2D, 0, GL_RGB, width, height, 0, GL_RGB, GL_UNSIGNED_BYTE, pixels);

	if (useSobel) {
		drawScreenGrid(false);
	}
	else {
		for (int i = 0; i < poly->nquads; i++)
		{
			Quad* qtemp = poly->qlist[i];
			glBegin(GL_QUADS);
			for (int j = 0; j < 4; j++)
			{
				Vertex* vtemp = qtemp->verts[j];
				double tx, ty, dummy;
				gluProject((GLdouble)vtemp->x, (GLdouble)vtemp->y, (GLdouble)vtemp->z,
					modelview_matrix, projection_matrix, viewport, &tx, &ty, &dummy);
				tx = tx / width;
				ty = ty / height;
				glTexCoord2f(tx, ty);
				glVertex3d(vtemp->x, vtemp->y, vtemp->z);
			}
			glEnd();
		}
	}
	glDisable(GL_TEXTURE_2D);
	glDisable(GL_BLEND);
	glShadeModel(GL_SMOOTH);
}
