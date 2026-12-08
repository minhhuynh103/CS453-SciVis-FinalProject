#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <fstream>
#include <sstream>
#include <random>
#include <ctime>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
#include <algorithm>

#include "glError.h"
#include "GL/glew.h"
#include "GL/freeglut.h"
#include "ply.h"
#include "icVector.h"
#include "icMatrix.h"
#include "polyhedron.h"
#include "trackball.h"
#include "tmatrix.h"
#include "ibfv.h"
#include "drawPoly.h"
#include "drawUtil.h"
#include <iostream>
#include "project1.h"
#include "project2.h"
#include "project3.h"
#include "outline.h"
#include "trace_view.h"
#include "virion_set.h"
#include "inflate.h"
#include "spikes.h"
#include <iomanip>

#ifdef _WIN32
#include <direct.h>
#define CHDIR _chdir
#else
#include <unistd.h>
#define CHDIR chdir
#endif

Polyhedron* poly = NULL;

// Step 1: tracing virion outlines on a cryo-EM image
OutlineSet outlines;
TraceImage trace_image;
bool trace_mode = false;    // 'o': show the image, left click adds outline points
bool trace_spikes = false;  // 'k': left click marks spikes instead
std::string outline_file;    // <image>_outlines.txt, next to the image
std::vector<std::pair<std::string, double>> trace_list;  // images + nm/pixel, from data/cryoem/images.txt
int trace_index = -1;        // position of the current image in trace_list

// Step 2: fitted and aligned virions
VirionSet virion_set;
int align_view = 0;          // 'g': 0 off, 1 ellipse fits, 2 aligned, 3 shape model, 4 generated grid, 5 3D body, 6 depth image

// Step 3: shape model and generated outlines
ShapeModel shape_model;
std::vector<std::vector<icVector2>> generated;  // generated outlines (nm, canonical frame)
std::mt19937 shape_rng(553);
const int num_generated = 8;
double shape_correlation = 0.0;  // 'J': 0 = paper (independent angles), 0.8 = our correlated variant
void generateShapes();
void printShapeEvaluation(FILE* out = stdout);

// Step 4: 3D virion body
VirionBody virion_body;
int body_source = 0;          // 'f': 0 = first generated outline, 1..n = traced virion n
double body_flatness = 1.0;   // '+' / '-': FI = d3 / d2
bool body_colormap = false;   // 'y': rainbow by height
bool body_wireframe = false;  // 'Y': triangle edges
void buildBody();
void printBody(const VirionBody& b, const std::string& name, FILE* out);
bool loadVirions();
void writeResults(const char* path);

void loadTraceList();
std::string outlineFileFor(const std::string& imagePath);
void showAlignment();
bool openTraceImage(const std::string& path);
void switchTraceImage(int step);
IBFV* ibfv = NULL;
ScalarTopology* stopo = NULL;

VectorTopology* vtopo = NULL;

char* ibfv_image = NULL;
// last IBFV mode, to rebuild it when the window is resized
char* ibfv_last_noise = NULL;
bool ibfv_last_sobel = false;

/*scene related variables*/
const float zoomspeed = 0.9;
int win_width = 1024;
int win_height = 1024;
float aspectRatio = win_width / win_height;
const int view_mode = 0;		// 0 = othogonal, 1=perspective
const double radius_factor = 0.9;

/*
Use keys 1 to 0 to switch among different display modes.
Each display mode can be designed to show one type 
visualization result.

display mode 1: solid rendering
display mode 2: wireframe rendering
display mode 3: image based flow visualization (IBFV)
display mode 4: grayscale color scheme
display mode 5: bi-color color scheme
display mode 6: rainbow heat map color scheme
display mode 7-?: your visualizations
*/
int display_mode = 1;

// toggle height field with the 'h' key
bool use_height = false;
// toggle scalar field topology with the 's' key
bool draw_stopo = false;
// toggle vector field topology with the 'v' key
bool draw_vtopo = false;
bool pick_streamline = false;

/*User Interaction related variabes*/
float s_old, t_old;
float rotmat[4][4];
double zoom = 1.0;
double translation[2] = { 0, 0 };
int mouse_mode = -2;	// -1 = no action, 1 = tranlate y, 2 = rotate

namespace {

// Step 5 opens a separate view of the existing body with its own saved camera.
// The standard body, traces and all original keyboard actions keep their views.
enum SpikeCommand {
	SpikeView, SpikeSurface, SpikeCountDown, SpikeCountUp, SpikeSpacingDown,
	SpikeSpacingUp, SpikeDensity, SpikeVisibility, SpikeData, SpikeReset
};

struct SpikeInspection {
	bool active = false;
	bool preferMesh = true;
	bool usingMesh = false;
	bool density = false;
	bool visible = true;
	bool projected = false;
	int count = 72;
	int spacing = 14;  // percent of the surface radius
	icVector3 center;
	double radius = 1.0;
	std::vector<Spike> placed;
	SpikeHistogram surface;
	SpikeHistogram marks;
	std::string markSource;
	std::string notice;
	float savedRotation[4][4];
	double savedZoom, savedPan[2];
} spikeInspection;

void closeSpikeInspection()
{
	if (!spikeInspection.active)
		return;
	spikeInspection.active = false;
	memcpy(rotmat, spikeInspection.savedRotation, sizeof(rotmat));
	zoom = spikeInspection.savedZoom;
	translation[0] = spikeInspection.savedPan[0];
	translation[1] = spikeInspection.savedPan[1];
	mouse_mode = -1;
	glutPostRedisplay();
}

void rebuildSpikeInspection()
{
	auto& view = spikeInspection;
	const TriMesh& body = virion_body.mesh;
	view.usingMesh = view.preferMesh && spikeMeshFrame(body, view.center, view.radius);
	if (!view.usingMesh) {
		view.center.set(0.0);
		view.radius = 1.0;
	}
	const double distance = view.radius * view.spacing / 100.0;
	constexpr unsigned seed = 453;
	if (view.usingMesh) {
		view.placed = placeOnMesh(body, view.count, distance, seed);
		view.surface = meshSpikeHistogram(body, view.placed);
	} else {
		view.placed = placeOnSphere(view.count, view.radius, distance, seed);
		view.surface = sphereSpikeHistogram(view.placed, view.radius);
	}

	view.marks = imageSpikeHistogram();
	if (view.usingMesh && body_source > 0 && static_cast<size_t>(body_source) <= virion_set.virions.size()) {
		const auto& source = virion_set.virions[body_source - 1];
		addAlignedSpikeMarks(view.marks, source.alignedSpikes);
		view.markSource = source.name;
	} else {
		for (const auto& source : virion_set.virions)
			addAlignedSpikeMarks(view.marks, source.alignedSpikes);
		view.markSource = "all loaded outlines";
	}
	if (virion_set.virions.empty()) {
		view.marks = syntheticSpikeMarks();
		view.markSource = "synthetic test marks";
	}
}

void spikeCommand(int action)
{
	auto& view = spikeInspection;
	if (action == SpikeView && view.active) {
		closeSpikeInspection();
		return;
	}
	bool rebuild = !view.active;
	if (!view.active) {
		memcpy(view.savedRotation, rotmat, sizeof(rotmat));
		view.savedZoom = zoom;
		view.savedPan[0] = translation[0];
		view.savedPan[1] = translation[1];
		zoom = 1.0;
		translation[0] = translation[1] = 0.0;
		mouse_mode = -1;
		view.active = true;
	}
	view.notice.clear();
	switch (action) {
	case SpikeSurface:
		if (virion_body.mesh.tris.empty())
			view.notice = "Press g five times in the original viewer to build the 3D body.";
		else {
			view.preferMesh = rebuild ? !view.preferMesh : !view.usingMesh;
			rebuild = true;
		}
		break;
	case SpikeCountDown:
	case SpikeCountUp:
		view.count = std::max(0, std::min(1200, view.count + (action == SpikeCountUp ? 12 : -12)));
		rebuild = true;
		break;
	case SpikeSpacingDown:
	case SpikeSpacingUp:
		view.spacing = std::max(0, std::min(100, view.spacing + (action == SpikeSpacingUp ? 2 : -2)));
		rebuild = true;
		break;
	case SpikeDensity:
		view.density = !view.density;
		break;
	case SpikeVisibility:
		view.visible = !view.visible;
		break;
	case SpikeData:
		view.projected = !view.projected;
		view.density = true;
		break;
	case SpikeReset:
		view.count = 72;
		view.spacing = 14;
		view.preferMesh = true;
		view.density = view.projected = false;
		view.visible = true;
		mat_ident(rotmat);
		translation[0] = translation[1] = 0.0;
		zoom = 1.0;
		rebuild = true;
		break;
	}
	if (rebuild)
		rebuildSpikeInspection();
	glutPostRedisplay();
}

void attachSpikeMenu()
{
	glutCreateMenu(spikeCommand);
	glutAddMenuEntry("Open / close spike inspection (F1)", SpikeView);
	glutAddMenuEntry("Switch sphere / inflated mesh (F2)", SpikeSurface);
	glutAddMenuEntry("Decrease spike count (F3)", SpikeCountDown);
	glutAddMenuEntry("Increase spike count (F4)", SpikeCountUp);
	glutAddMenuEntry("Decrease minimum spacing (F6)", SpikeSpacingDown);
	glutAddMenuEntry("Increase minimum spacing (F7)", SpikeSpacingUp);
	glutAddMenuEntry("Toggle density map (F8)", SpikeDensity);
	glutAddMenuEntry("Show / hide spike glyphs (F9)", SpikeVisibility);
	glutAddMenuEntry("Surface patches / aligned marks (F12)", SpikeData);
	glutAddMenuEntry("Reset spike inspection (F11)", SpikeReset);
	glutAttachMenu(GLUT_MIDDLE_BUTTON);
}

} // namespace


/******************************************************************************
Forward declaration of functions
******************************************************************************/

void init(void);
void set_view(GLenum mode);
void set_scene(GLenum mode, Polyhedron* poly);
int processHits(GLint hits, GLuint buffer[]);
void display(void);

/*glut attaching functions*/
void keyboard(unsigned char key, int x, int y);
void motion(int x, int y);
void display(void);
void mouse(int button, int state, int x, int y);
void mousewheel(int wheel, int direction, int x, int y);
void special(int key, int x, int y);
void reshape(int width, int height);
void startIBFV(char* noise_image, bool sobel);
bool pickWorldPoint(int x, int y, double& wx, double& wy);


/******************************************************************************
Main program.
******************************************************************************/

int main(int argc, char* argv[])
{
	// Run from the project folder, so data/... paths work no matter how the
	// program is started (Visual Studio "Open Folder", the .slnx, or a terminal)
#ifdef SCIVIS_ROOT
	if (CHDIR(SCIVIS_ROOT) != 0)
		printf("Could not switch to the project folder %s\n", SCIVIS_ROOT);
#endif

	// Defaults when no arguments are given: test mesh + test cryo-EM image
	const char* mesh_file = "data/fun_shapes/simple_quad.ply";
	static char default_image[] = "data/cryoem/paper_fig3.png";
	ibfv_image = default_image;
	if (argc >= 2)
		mesh_file = argv[1];
	if (argc >= 3)
		ibfv_image = argv[2];
	else if (argc == 2)
		ibfv_image = NULL;  // a mesh alone, as in Project 3

	/*load mesh from ply file*/
	FILE* this_file = fopen(mesh_file, "r");
	if (!this_file)
	{
		printf("Could not open %s\nUsage: learnply <mesh.ply> [image]\n", mesh_file);
		return 1;
	}
	poly = new Polyhedron(this_file);
	
	
	/*initialize the mesh*/
	poly->initialize(); // initialize the mesh
	poly->write_info();

	printf("\nKeys: 1 solid | 2 wireframe | 3 IBFV (.ply field; photo as noise if given) | v toggle singularities\n"
		"      e Sobel field + noise | E Sobel field + image | t across/along edges | [ ] Sobel threshold\n"
		"      p pick-streamline mode (left click = seed) | z clear streamlines | x separatrices | a evenly-spaced streamlines\n"
		"      r reset view | Esc quit\n"
		"Trace (2nd argument = cryo-EM image):\n"
		"      o trace mode on/off (left click = add point) | k outline points / spike marks\n"
		"      b close outline, start next | u undo | m set nm per pixel | w save | l load | i list outlines\n"
		"      . next image | , previous image (images listed in data/cryoem/images.txt; switching saves first)\n"
		"Align: g cycle views: fits -> aligned -> shape model -> generated -> 3D body -> depth image -> off\n"
		"      j new generated outlines | J paper / correlated sampling\n"
		"3D:   f outline to inflate | + - flatness | y color by height | Y wireframe | P save data/virion_body.ply\n"
		"      R write all results (Steps 1-4) to data/results.txt\n\n");

	/*initialize scalar field topology*/
	stopo = new ScalarTopology(poly);


	/*initialize vector field topology*/
	vtopo = new VectorTopology(poly);


	/*init glut and create window*/
	glutInit(&argc, argv);
	glutInitDisplayMode(GLUT_DOUBLE | GLUT_RGB | GLUT_DEPTH);
	glutInitWindowPosition(20, 20);
	glutInitWindowSize(win_width, win_height);
	glutCreateWindow("Scientific Visualization");

	/*initialize openGL*/
	init();

	/*cryo-EM image for tracing (needs the GL context, so after init)*/
	loadTraceList();
	if (ibfv_image)
		openTraceImage(ibfv_image);

	/*the render function and callback registration*/
	glutKeyboardFunc(keyboard);
	glutDisplayFunc(display);
	glutMotionFunc(motion);
	glutMouseFunc(mouse);
#ifdef _WIN32
	glutMouseWheelFunc(mousewheel);
#endif //_WIN32
	glutSpecialFunc(special);
	glutReshapeFunc(reshape);
	attachSpikeMenu();
	printf("Step 5: F1 or middle-click for spike inspection; press g five times first to inspect the inflated body.\n");

	/*event processing loop*/
	glutMainLoop();
	
	/*clear memory before exit*/
	poly->finalize();	// finalize everything
	if (ibfv)
	{
		ibfv->freepixels();
		delete(ibfv);
	}
	delete(vtopo);
	delete(stopo);
	delete(poly);

	return 0;
}


/******************************************************************************
Init scene
******************************************************************************/

void init(void) {

	mat_ident(rotmat);

	/* select clearing color */
	glClearColor(0.0, 0.0, 0.0, 0.0);  // background
	glShadeModel(GL_FLAT);
	glPolygonMode(GL_FRONT, GL_FILL);

	glDisable(GL_DITHER);
	glEnable(GL_DEPTH_TEST);
	glDepthFunc(GL_LESS);

	//set pixel storage modes
	glPixelStorei(GL_PACK_ALIGNMENT, 1);

	glEnable(GL_NORMALIZE);
	if (poly->orientation == 0)
		glFrontFace(GL_CW);
	else
		glFrontFace(GL_CCW);
}


/******************************************************************************
Set projection mode
******************************************************************************/

void set_view(GLenum mode)
{
	GLfloat light_ambient0[] = { 0.3, 0.3, 0.3, 1.0 };
	GLfloat light_diffuse0[] = { 0.7, 0.7, 0.7, 1.0 };
	GLfloat light_specular0[] = { 0.0, 0.0, 0.0, 1.0 };

	GLfloat light_ambient1[] = { 0.0, 0.0, 0.0, 1.0 };
	GLfloat light_diffuse1[] = { 0.5, 0.5, 0.5, 1.0 };
	GLfloat light_specular1[] = { 0.0, 0.0, 0.0, 1.0 };

	glLightfv(GL_LIGHT0, GL_AMBIENT, light_ambient0);
	glLightfv(GL_LIGHT0, GL_DIFFUSE, light_diffuse0);
	glLightfv(GL_LIGHT0, GL_SPECULAR, light_specular0);

	glLightfv(GL_LIGHT1, GL_AMBIENT, light_ambient1);
	glLightfv(GL_LIGHT1, GL_DIFFUSE, light_diffuse1);
	glLightfv(GL_LIGHT1, GL_SPECULAR, light_specular1);


	glMatrixMode(GL_PROJECTION);
	if (mode == GL_RENDER)
		glLoadIdentity();

	/*if (view_mode == 0)
		glOrtho(-radius_factor * zoom, radius_factor * zoom, -radius_factor * zoom, radius_factor * zoom, 0.0, 40.0);
	else
		glFrustum(-radius_factor * zoom, radius_factor * zoom, -radius_factor, radius_factor, -1000, 1000);*/

	if (aspectRatio >= 1.0) 
	{
		if (view_mode == 0)
			glOrtho(-radius_factor * zoom * aspectRatio, radius_factor * zoom * aspectRatio, -radius_factor * zoom, radius_factor * zoom, -1000, 1000);
		else
			glFrustum(-radius_factor * zoom * aspectRatio, radius_factor * zoom * aspectRatio, -radius_factor * zoom, radius_factor * zoom, 0.1, 1000);
	}
	else 
	{
		if (view_mode == 0)
			glOrtho(-radius_factor * zoom, radius_factor * zoom, -radius_factor * zoom / aspectRatio, radius_factor * zoom / aspectRatio, -1000, 1000);
		else
			glFrustum(-radius_factor * zoom, radius_factor * zoom, -radius_factor * zoom / aspectRatio, radius_factor * zoom / aspectRatio, 0.1, 1000);
	}

	GLfloat light_position[3];
	glMatrixMode(GL_MODELVIEW);
	glLoadIdentity();
	light_position[0] = 5.5;
	light_position[1] = 0.0;
	light_position[2] = 0.0;
	glLightfv(GL_LIGHT0, GL_POSITION, light_position);
	light_position[0] = -0.1;
	light_position[1] = 0.0;
	light_position[2] = 0.0;
	glLightfv(GL_LIGHT2, GL_POSITION, light_position);
}


/******************************************************************************
Update the scene
******************************************************************************/

void set_scene(GLenum mode, Polyhedron* poly)
{
	glTranslatef(translation[0], translation[1], -3.0);

	/*multiply rotmat to current mat*/
	{
		int i, j, index = 0;

		GLfloat mat[16];

		for (i = 0; i < 4; i++)
			for (j = 0; j < 4; j++)
				mat[index++] = rotmat[i][j];

		glMultMatrixf(mat);
	}

	glScalef(0.9 / poly->radius, 0.9 / poly->radius, 0.9 / poly->radius);
	glTranslatef(-poly->center.entry[0], -poly->center.entry[1], -poly->center.entry[2]);
}


/******************************************************************************
Pick objects from the scene
******************************************************************************/

int processHits(GLint hits, GLuint buffer[])
{
	unsigned int i, j;
	GLuint names, * ptr;
	double smallest_depth = 1.0e+20, current_depth;
	int seed_id = -1;
	unsigned char need_to_update;

	ptr = (GLuint*)buffer;
	for (i = 0; i < hits; i++) {  /* for each hit  */
		need_to_update = 0;
		names = *ptr;
		ptr++;

		current_depth = (double)*ptr / 0x7fffffff;
		if (current_depth < smallest_depth) {
			smallest_depth = current_depth;
			need_to_update = 1;
		}
		ptr++;
		current_depth = (double)*ptr / 0x7fffffff;
		if (current_depth < smallest_depth) {
			smallest_depth = current_depth;
			need_to_update = 1;
		}
		ptr++;
		for (j = 0; j < names; j++) {  /* for each name */
			if (need_to_update == 1)
				seed_id = *ptr - 1;
			ptr++;
		}
	}
	return seed_id;
}


// start IBFV (optional image noise / Sobel field)

void startIBFV(char* noise_image, bool sobel)
{
	if (sobel && ibfv_image == NULL) {
		std::cerr << "Sobel needs an image: add it as the 2nd command-line argument "
			"(e.g. data/vector_data/v1.ply data/image/geo_shape.png)" << std::endl;
		return;
	}

	if (ibfv) {
		delete ibfv;
		ibfv = NULL;
	}

	ibfv_last_noise = noise_image;
	ibfv_last_sobel = sobel;

	ibfv = new IBFV(poly, win_width, win_height, noise_image);
	if (sobel)
		ibfv->readSobelImage(ibfv_image);

	display_mode = 3;
	glutPostRedisplay();
}


// screen point -> data point on the z = 0 plane

bool pickWorldPoint(int x, int y, double& wx, double& wy)
{
	set_view(GL_RENDER);
	set_scene(GL_RENDER, poly);

	GLdouble modelview[16], projection[16];
	GLint viewport[4];
	glGetDoublev(GL_MODELVIEW_MATRIX, modelview);
	glGetDoublev(GL_PROJECTION_MATRIX, projection);
	glGetIntegerv(GL_VIEWPORT, viewport);

	const double winX = (double)x;
	const double winY = (double)(viewport[3] - y);
	double n[3], f[3];
	if (!gluUnProject(winX, winY, 0.0, modelview, projection, viewport, &n[0], &n[1], &n[2]) ||
		!gluUnProject(winX, winY, 1.0, modelview, projection, viewport, &f[0], &f[1], &f[2]))
		return false;

	const double dz = f[2] - n[2];
	if (std::fabs(dz) < 1e-12)
		return false;
	const double t = -n[2] / dz;
	wx = n[0] + t * (f[0] - n[0]);
	wy = n[1] + t * (f[1] - n[1]);
	return true;
}


/******************************************************************************
Process a keyboard action.  In particular, exit the program when an
"escape" is pressed in the window.
******************************************************************************/

void keyboard(unsigned char key, int x, int y) 
{
	// Leave the inspector before handling a command in the original viewer.
	if (key != 'r')
		closeSpikeInspection();


	switch (key) 
	{
	case 27: // escape key to exit program
	{
		poly->finalize();  // finalize_everything
		exit(0);
	}
	break;
	case 'r': // reset camera viewpoint
	{
		mat_ident(rotmat);
		translation[0] = 0;
		translation[1] = 0;
		zoom = 1.0;
		glutPostRedisplay();
	}
	break;
	case 'h': // toggle height field
	{
		use_height = !use_height;
		if (use_height)
			height(poly);
		else
			resetHeight(poly);
		glutPostRedisplay();
	}
	break;
	case 'v':
	{
		draw_vtopo = !draw_vtopo;
		glutPostRedisplay();
	}
	break;
	case 's': // toggle scalar field topology
	{
		draw_stopo = !draw_stopo;
		glutPostRedisplay();
	}
	break;
	case 'c': // draw a contour at a user specified value
	{
		double s = 0.0;
		std::cout << "Enter a scalar value to draw a contour: ";
		std::cin >> s;
		stopo->calcUserContour(s);
		draw_stopo = true;
		glutPostRedisplay();
	}
	break;
	case 'n': // draw evenly spaced contours given an input n
	{
		int n = 0;
		std::cout << "Enter a number of evenly spaced contours: ";
		std::cin >> n;
		stopo->calcSpacedContours(n);
		draw_stopo = true;
		glutPostRedisplay();
	}
	break;
	case '1': // solid rendering
	{
		display_mode = 1;
		glutPostRedisplay();
	}
	break;
	case '2': // wireframe rendering
	{
		display_mode = 2;
		glutPostRedisplay();
	}
	break;
	case '3': // IBFV (image as noise if given)
		startIBFV(ibfv_image, false);
		break;
	case 'e': // Sobel field + noise
		startIBFV(NULL, true);
		break;
	case 'E': // Sobel field + image
		startIBFV(ibfv_image, true);
		break;
	case 't': // Sobel: across / along edges
		if (ibfv && ibfv->isSobel()) {
			ibfv->sobelTangent = !ibfv->sobelTangent;
			std::cout << "Sobel flow: " << (ibfv->sobelTangent ? "along edges (tangent)" : "across edges (gradient)") << std::endl;
		}
		glutPostRedisplay();
		break;
	case 'p': // streamline picking mode
		pick_streamline = !pick_streamline;
		std::cout << "Streamline picking " << (pick_streamline ? "ON: left-click to seed (pan is disabled)" : "OFF") << std::endl;
		break;
	case 'z': // clear streamlines
		if (vtopo) vtopo->clearStreamlines();
		glutPostRedisplay();
		break;
	case 'x': // separatrices
		if (vtopo) {
			vtopo->showSeparatrices = !vtopo->showSeparatrices;
			if (vtopo->showSeparatrices)
				vtopo->computeSeparatrices();
		}
		glutPostRedisplay();
		break;
	case 'a': // evenly-spaced streamlines
		if (vtopo) {
			vtopo->showEvenlySpaced = !vtopo->showEvenlySpaced;
			if (vtopo->showEvenlySpaced)
				vtopo->computeEvenlySpaced();
		}
		glutPostRedisplay();
		break;
	case '[': // Sobel threshold
	case ']':
		if (ibfv && ibfv->isSobel()) {
			ibfv->sobelThreshold = std::max(0.0f, std::min(0.95f, ibfv->sobelThreshold + (key == ']' ? 0.05f : -0.05f)));
			std::cout << "Sobel threshold: " << ibfv->sobelThreshold << std::endl;
		}
		glutPostRedisplay();
		break;
	case '4':
	{
		display_mode = 4;
		glutPostRedisplay();
	}
	break;
	case '5':
	{
		display_mode = 5;
		glutPostRedisplay();
	}
	break;
	case '6':
	{
		display_mode = 6;
		glutPostRedisplay();
	}
	break;
	case '7':
	{
		display_mode = 7;
		glutPostRedisplay();
	}
	break;
	case '8':
	{
		display_mode = 8;
		glutPostRedisplay();
	}
	break;
	case '9':
	{
		display_mode = 9;
		glutPostRedisplay();
	}
	break;
	/* ---- Step 1: tracing ---- */
	case 'o': // trace mode on/off
		if (!trace_image.loaded()) {
			std::cout << "No trace image. Run with an image as the 2nd argument, e.g.\n"
				"  data/fun_shapes/simple_quad.ply data/cryoem/paper_fig3.png" << std::endl;
			break;
		}
		trace_mode = !trace_mode;
		if (trace_mode) {
			pick_streamline = false;
			mat_ident(rotmat);  // tracing works on the flat image: reset rotation
		}
		std::cout << "Trace mode " << (trace_mode ? "ON: left click adds " : "OFF")
			<< (trace_mode ? (trace_spikes ? "spike marks" : "outline points") : "") << std::endl;
		glutPostRedisplay();
		break;
	case 'k': // click adds outline points or spike marks
		trace_spikes = !trace_spikes;
		std::cout << "Left click now adds " << (trace_spikes ? "spike marks" : "outline points") << std::endl;
		break;
	case 'b': // close the current outline; the next click starts a new one
		outlines.closeOutline();
		glutPostRedisplay();
		break;
	case 'u': // undo last point (or spike mark)
		outlines.undo(trace_spikes);
		glutPostRedisplay();
		break;
	case 'm': // image scale
	{
		std::cout << "Enter nm per pixel (scale bar length in nm / its length in pixels): ";
		std::cin >> outlines.nmPerPixel;
		std::cout << "Scale set to " << outlines.nmPerPixel << " nm/pixel" << std::endl;
	}
	break;
	case 'w': // save outlines
		if (!outline_file.empty()) outlines.save(outline_file);
		break;
	case 'l': // load outlines
		if (!outline_file.empty()) outlines.load(outline_file);
		glutPostRedisplay();
		break;
	case '.': // next image (saves the current outlines first)
		switchTraceImage(+1);
		break;
	case ',': // previous image
		switchTraceImage(-1);
		break;
	case 'i': // list outlines
		outlines.printSummary();
		break;

	/* ---- Step 3: generate new outlines ---- */
	/* ---- Step 4: 3D body ---- */
	case 'f': // which outline to inflate
		if (!virion_set.virions.empty())
		{
			body_source = (body_source + 1) % ((int)virion_set.virions.size() + 1);
			buildBody();
			glutPostRedisplay();
		}
		break;
	case '+':
	case '=':
	case '-':
		if (!virion_set.virions.empty())
		{
			body_flatness += (key == '-') ? -0.05 : 0.05;
			body_flatness = std::min(std::max(body_flatness, 0.3), 1.5);
			buildBody();
			glutPostRedisplay();
		}
		break;
	case 'y':
		body_colormap = !body_colormap;
		glutPostRedisplay();
		break;
	case 'Y':
		body_wireframe = !body_wireframe;
		glutPostRedisplay();
		break;
	case 'R': // write every number for the report to data/results.txt
		writeResults("data/results.txt");
		break;
	case 'P':
		if (!virion_body.mesh.tris.empty())
		{
			if (virion_body.mesh.savePly("data/virion_body.ply"))
				std::cout << "Saved data/virion_body.ply (" << virion_body.mesh.verts.size() << " vertices, "
				<< virion_body.mesh.numTris() << " triangles, nm)" << std::endl;
		}
		break;

	case 'J': // paper sampling <-> correlated variant
		if (!shape_model.empty())
		{
			shape_correlation = (shape_correlation > 0.0) ? 0.0 : 0.8;
			std::cout << "Sampling: " << (shape_correlation > 0.0
				? "correlated variant (shared size factor, rho = 0.8)"
				: "paper (each angle independent)") << std::endl;
			generateShapes();
			glutPostRedisplay();
		}
		break;
	case 'j':
		if (!shape_model.empty())
		{
			generateShapes();
			std::cout << "Generated " << generated.size() << " new outlines" << std::endl;
			if (align_view >= 5 && body_source == 0) buildBody();
			glutPostRedisplay();
		}
		break;

	/* ---- Step 2: ellipse fit and alignment ---- */
	case 'g': // cycle: ellipse fits -> aligned -> shape model -> generated -> 3D body -> depth image -> off
		align_view = (align_view + 1) % 7;
		if (align_view == 1)
			showAlignment();
		if (align_view == 5)
			buildBody();
		if (align_view > 0) trace_mode = false;
		if (align_view != 5) mat_ident(rotmat);  // flat views: no rotation
		else
		{
			// start tilted by 60 degrees about x, so the 3D shape is visible right away
			mat_ident(rotmat);
			double a = -60.0 * 3.14159265358979 / 180.0;
			rotmat[1][1] = (float)std::cos(a); rotmat[1][2] = (float)-std::sin(a);
			rotmat[2][1] = (float)std::sin(a); rotmat[2][2] = (float)std::cos(a);
		}
		std::cout << (align_view == 1 ? "View: ellipse fits (orange = traced, blue = ellipse, green = spikes)"
			: align_view == 2 ? "View: all outlines aligned (center at 0, major axis horizontal)"
			: align_view == 3 ? "View: shape model (gray = inputs + augmented copies, dashed = min/max, black = mean, colors = generated); j = new samples"
			: align_view == 4 ? "View: generated outlines; j = new samples"
			: align_view == 5 ? "View: 3D virion body (right drag = rotate, f = source, +/- = flatness, y = color by height, Y = wireframe, P = save PLY)"
			: align_view == 6 ? "View: depth image after the Gaussian cascade (white = 1)"
			: "Alignment view off") << std::endl;
		glutPostRedisplay();
		break;

	default:
		glutPostRedisplay();
		break;
	}
}


/******************************************************************************
Callback function for dragging mouse
******************************************************************************/

void motion(int x, int y) {
	float r[4];
	float s, t;

	s = (2.0 * x - win_width) / win_width;
	t = (2.0 * (win_height - y) - win_height) / win_height;

	if ((s == s_old) && (t == t_old))
		return;

	switch (mouse_mode) {
	case 2:

		Quaternion rvec;

		mat_to_quat(rotmat, rvec);
		trackball(r, s_old, t_old, s, t);
		add_quats(r, rvec, rvec);
		quat_to_mat(rvec, rotmat);

		s_old = s;
		t_old = t;

		display();
		break;

	case 1:

		translation[0] += (s - s_old);
		translation[1] += (t - t_old);

		s_old = s;
		t_old = t;

		display();
		break;
	}
}


/******************************************************************************
Callback function for mouse clicks
******************************************************************************/

void mouse(int button, int state, int x, int y) {

	if (spikeInspection.active && (button == GLUT_LEFT_BUTTON || button == GLUT_RIGHT_BUTTON)) {
		mouse_mode = -1;
		if (state == GLUT_DOWN && win_width > 0 && win_height > 0) {
			s_old = (2.0f * x - win_width) / win_width;
			t_old = (2.0f * (win_height - y) - win_height) / win_height;
			mouse_mode = button == GLUT_RIGHT_BUTTON ? 2 : 1;
		}
		return;
	}

	int key = glutGetModifiers();

	// tracing: left click adds an outline point or a spike mark on the image
	if (trace_mode && button == GLUT_LEFT_BUTTON && key == 0) {
		if (state == GLUT_UP) {
			double wx, wy;
			if (pickWorldPoint(x, y, wx, wy)) {
				icVector2 px = trace_image.worldToImage(wx, wy);
				if (trace_image.inside(px)) {
					if (trace_spikes)
						outlines.addSpike(px.x, px.y);
					else
						outlines.addPoint(px.x, px.y);
				}
			}
			glutPostRedisplay();
		}
		mouse_mode = -1;
		return;
	}

	// streamline picking
	if (pick_streamline && button == GLUT_LEFT_BUTTON && key == 0) {
		if (state == GLUT_UP) {
			double wx, wy;
			if (vtopo && pickWorldPoint(x, y, wx, wy))
				vtopo->addStreamline(wx, wy);
			glutPostRedisplay();
		}
		mouse_mode = -1;
		return;
	}

	if (button == GLUT_LEFT_BUTTON || button == GLUT_RIGHT_BUTTON) {
		
		if (state == GLUT_DOWN) {
			float xsize = (float)win_width;
			float ysize = (float)win_height;

			float s = (2.0 * x - win_width) / win_width;
			float t = (2.0 * (win_height - y) - win_height) / win_height;

			s_old = s;
			t_old = t;

			/*translate*/
			if (button == GLUT_LEFT_BUTTON)
			{
				mouse_mode = 1;
			}

			/*rotate*/
			if (button == GLUT_RIGHT_BUTTON)
			{
				mouse_mode = 2;
			}
		}
		else if (state == GLUT_UP) {

			if (button == GLUT_LEFT_BUTTON && key == GLUT_ACTIVE_SHIFT) {  // build up the selection feedback mode

				/*select face*/

				GLuint selectBuf[512];
				GLint hits;
				GLint viewport[4];

				glGetIntegerv(GL_VIEWPORT, viewport);

				glSelectBuffer(512, selectBuf);
				(void)glRenderMode(GL_SELECT);

				glInitNames();
				glPushName(0);

				glMatrixMode(GL_PROJECTION);
				glPushMatrix();
				glLoadIdentity();

				/*create 5x5 pixel picking region near cursor location */
				gluPickMatrix((GLdouble)x, (GLdouble)(viewport[3] - y), 1.0, 1.0, viewport);

				set_view(GL_SELECT);
				set_scene(GL_SELECT, poly);
				display_quads(GL_SELECT, poly);

				glMatrixMode(GL_PROJECTION);
				glPopMatrix();
				glFlush();

				glMatrixMode(GL_MODELVIEW);

				hits = glRenderMode(GL_RENDER);
				poly->selected_quad = processHits(hits, selectBuf);
				printf("Selected quad id = %d\n", poly->selected_quad);
				glutPostRedisplay();

				CHECK_GL_ERROR();

			}
			else if (button == GLUT_LEFT_BUTTON && key == GLUT_ACTIVE_CTRL)
			{
				/*select vertex*/

				GLuint selectBuf[512];
				GLint hits;
				GLint viewport[4];

				glGetIntegerv(GL_VIEWPORT, viewport);

				glSelectBuffer(512, selectBuf);
				(void)glRenderMode(GL_SELECT);

				glInitNames();
				glPushName(0);

				glMatrixMode(GL_PROJECTION);
				glPushMatrix();
				glLoadIdentity();

				/*  create 5x5 pixel picking region near cursor location */
				gluPickMatrix((GLdouble)x, (GLdouble)(viewport[3] - y), 1.0, 1.0, viewport);

				set_view(GL_SELECT);
				set_scene(GL_SELECT, poly);
				display_vertices(GL_SELECT, poly);

				glMatrixMode(GL_PROJECTION);
				glPopMatrix();
				glFlush();

				glMatrixMode(GL_MODELVIEW);

				hits = glRenderMode(GL_RENDER);
				poly->selected_vertex = processHits(hits, selectBuf);
				printf("Selected vert id = %d\n", poly->selected_vertex);
				glutPostRedisplay();

			}

			mouse_mode = -1;
		}
	}
}


/******************************************************************************
Callback function for mouse wheel scroll
******************************************************************************/

void mousewheel(int wheel, int direction, int x, int y) {
	if (direction == 1) {
		zoom *= zoomspeed;
		glutPostRedisplay();
	}
	else if (direction == -1) {
		zoom /= zoomspeed;
		glutPostRedisplay();
	}
}


/******************************************************************************
Callback function for special keys (e.g. arrow keys)
******************************************************************************/

void special(int key, int x, int y) {
	switch (key) {
	case GLUT_KEY_F1: spikeCommand(SpikeView); return;
	case GLUT_KEY_F2: spikeCommand(SpikeSurface); return;
	case GLUT_KEY_F3: spikeCommand(SpikeCountDown); return;
	case GLUT_KEY_F4: spikeCommand(SpikeCountUp); return;
	case GLUT_KEY_F6: spikeCommand(SpikeSpacingDown); return;
	case GLUT_KEY_F7: spikeCommand(SpikeSpacingUp); return;
	case GLUT_KEY_F8: spikeCommand(SpikeDensity); return;
	case GLUT_KEY_F9: spikeCommand(SpikeVisibility); return;
	case GLUT_KEY_F11: spikeCommand(SpikeReset); return;
	case GLUT_KEY_F12: spikeCommand(SpikeData); return;
	case GLUT_KEY_UP:
		mousewheel(0, 1, 0, 0);
		break;
	case GLUT_KEY_DOWN:
		mousewheel(0, -1, 0, 0);
		break;
	}
}


/******************************************************************************
Callback function for window reshaping
******************************************************************************/

void reshape(int width, int height)
{
	win_width = width;
	win_height = height;

	aspectRatio = (float)width / (float)height;

	glViewport(0, 0, width, height);

	set_view(GL_RENDER);

	// IBFV buffers are sized to the window: rebuild them at the new size
	if (ibfv && display_mode == 3)
		startIBFV(ibfv_last_noise, ibfv_last_sobel);
}


/******************************************************************************
Callback function for scene display
******************************************************************************/

namespace {

void spikeText(int x, int y, void* font, const std::string& text)
{
	glRasterPos2i(x, y);
	glutBitmapString(font, reinterpret_cast<const unsigned char*>(text.c_str()));
}

std::string densityLabel(double value)
{
	std::ostringstream label;
	label << std::setprecision(3) << value;
	return label.str();
}

void drawSpikeOverlay(const SpikeHistogram* histogram)
{
	const auto& view = spikeInspection;
	glMatrixMode(GL_PROJECTION);
	glPushMatrix();
	glLoadIdentity();
	glOrtho(0, win_width, win_height, 0, -1, 1);
	glMatrixMode(GL_MODELVIEW);
	glPushMatrix();
	glLoadIdentity();
	glDisable(GL_LIGHTING);
	glDisable(GL_DEPTH_TEST);

	const int margin = 26;
	glColor3f(0.55f, 0.78f, 0.89f);
	spikeText(margin, 31, GLUT_BITMAP_HELVETICA_12, "CS453  /  SPIKE INSPECTION");
	glColor3f(0.92f, 0.96f, 1.0f);
	spikeText(margin, 60, GLUT_BITMAP_HELVETICA_18,
		view.usingMesh ? "Inflated virus body" : "Sphere baseline");
	std::ostringstream stats;
	stats << "Synthetic placement    " << view.placed.size() << " / " << view.count
		<< " placed     |     Minimum spacing " << view.spacing << "% of radius";
	if (!view.visible)
		stats << "     |     Spikes hidden";
	glColor3f(0.76f, 0.84f, 0.91f);
	spikeText(margin, 83, GLUT_BITMAP_HELVETICA_12, stats.str());
	if (!view.notice.empty() || view.placed.size() < static_cast<size_t>(view.count)) {
		glColor3f(1.0f, 0.73f, 0.48f);
		spikeText(margin, 105, GLUT_BITMAP_HELVETICA_12, view.notice.empty()
			? "Search limit reached at this count and spacing." : view.notice);
	}

	if (histogram) {
		const double peak = peakSpikeDensity(*histogram);
		const int top = win_height - 108;
		const int rampWidth = std::min(248, std::max(80, win_width - 2 * margin));
		std::string title = "Surface patch density";
		if (view.projected) {
			int marks = 0;
			for (const auto& bin : *histogram)
				marks += bin.count;
			title = "Projected 2D sectors  /  " + view.markSource + "  /  " + std::to_string(marks) + " marks";
		}
		glColor3f(0.86f, 0.92f, 0.97f);
		spikeText(margin, top - 9, GLUT_BITMAP_HELVETICA_12, title);
		glBegin(GL_QUAD_STRIP);
		for (int i = 0; i <= 64; ++i) {
			const auto color = spikeDensityColor(peak * i / 64.0, peak);
			const double x = margin + rampWidth * i / 64.0;
			glColor3fv(color.data());
			glVertex2d(x, top);
			glVertex2d(x, top + 10);
		}
		glEnd();
		glColor3f(0.76f, 0.84f, 0.91f);
		spikeText(margin, top + 25, GLUT_BITMAP_HELVETICA_12, "0");
		if (peak > 0.0) {
			spikeText(margin + rampWidth / 2 - 12, top + 25, GLUT_BITMAP_HELVETICA_12, densityLabel(peak / 2.0));
			spikeText(margin + rampWidth - 22, top + 25, GLUT_BITMAP_HELVETICA_12, densityLabel(peak));
		}
		spikeText(margin + rampWidth + 18, top + 10, GLUT_BITMAP_HELVETICA_12,
			view.projected ? "marks / radian" : view.usingMesh ? "spikes / nm^2" : "spikes / model unit^2");
	}

	glColor3f(0.21f, 0.31f, 0.41f);
	glBegin(GL_LINES);
	glVertex2i(margin, win_height - 59);
	glVertex2i(win_width - margin, win_height - 59);
	glEnd();
	glColor3f(0.77f, 0.85f, 0.92f);
	spikeText(margin, win_height - 39, GLUT_BITMAP_HELVETICA_12,
		"F1 Close    F2 Surface    F3/F4 Count    F6/F7 Spacing    F8 Density    F9 Spikes    F11 Reset    F12 Image marks");
	glColor3f(0.60f, 0.72f, 0.82f);
	spikeText(margin, win_height - 19, GLUT_BITMAP_HELVETICA_12,
		"Right drag Rotate    Left drag Pan    Wheel / Up or Down Zoom    Middle click Menu    r Reset camera");

	glPopMatrix();
	glMatrixMode(GL_PROJECTION);
	glPopMatrix();
	glMatrixMode(GL_MODELVIEW);
}

void displaySpikeInspection()
{
	if (win_width <= 0 || win_height <= 0)
		return;
	const auto& view = spikeInspection;
	glPushAttrib(GL_ALL_ATTRIB_BITS);
	glClearColor(0.046f, 0.072f, 0.11f, 1.0f);
	glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

	const double aspect = static_cast<double>(win_width) / win_height;
	const double halfWidth = 0.9 * zoom * std::max(1.0, aspect);
	const double halfHeight = 0.9 * zoom * std::max(1.0, 1.0 / aspect);
	glMatrixMode(GL_PROJECTION);
	glPushMatrix();
	glLoadIdentity();
	glOrtho(-halfWidth, halfWidth, -halfHeight, halfHeight, -100.0, 100.0);
	glMatrixMode(GL_MODELVIEW);
	glPushMatrix();
	glLoadIdentity();

	const GLfloat keyPos[] = {-2.0f, 3.5f, 4.0f, 0.0f};
	const GLfloat fillPos[] = {3.0f, 0.0f, -2.0f, 0.0f};
	const GLfloat keyColor[] = {0.80f, 0.85f, 0.90f, 1.0f};
	const GLfloat fillColor[] = {0.24f, 0.33f, 0.44f, 1.0f};
	const GLfloat ambient[] = {0.28f, 0.29f, 0.33f, 1.0f};
	glLightfv(GL_LIGHT0, GL_POSITION, keyPos);
	glLightfv(GL_LIGHT0, GL_DIFFUSE, keyColor);
	glLightfv(GL_LIGHT1, GL_POSITION, fillPos);
	glLightfv(GL_LIGHT1, GL_DIFFUSE, fillColor);
	glLightModelfv(GL_LIGHT_MODEL_AMBIENT, ambient);
	glEnable(GL_LIGHT0);
	glEnable(GL_LIGHT1);
	glDisable(GL_LIGHT2);
	glEnable(GL_DEPTH_TEST);
	glDisable(GL_CULL_FACE);
	glDisable(GL_TEXTURE_2D);
	glDisable(GL_BLEND);
	glDisable(GL_POLYGON_OFFSET_FILL);
	glEnable(GL_NORMALIZE);
	glShadeModel(GL_SMOOTH);
	glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
	glColorMaterial(GL_FRONT_AND_BACK, GL_AMBIENT_AND_DIFFUSE);
	glEnable(GL_COLOR_MATERIAL);

	glTranslated(translation[0], translation[1] + 0.018, -3.0);
	glMultMatrixf(&rotmat[0][0]);
	const double scale = 0.50 / view.radius;
	glScaled(scale, scale, scale);
	glTranslated(-view.center.x, -view.center.y, -view.center.z);

	const SpikeHistogram* histogram = view.density ? (view.projected ? &view.marks : &view.surface) : nullptr;
	if (histogram) {
		glDisable(GL_LIGHTING);
	} else {
		glEnable(GL_LIGHTING);
		glColor3f(0.19f, 0.50f, 0.64f);
	}
	if (view.usingMesh)
		drawSpikeMesh(virion_body.mesh, view.center, histogram, view.projected);
	else
		drawSpikeSphere(view.radius, histogram, view.projected);
	if (view.visible) {
		glEnable(GL_LIGHTING);
		drawSpikes(view.placed, spikeDisplayLength(view.radius));
	}

	glPopMatrix();
	glMatrixMode(GL_PROJECTION);
	glPopMatrix();
	drawSpikeOverlay(histogram);
	glPopAttrib();
	glutSwapBuffers();
	CHECK_GL_ERROR();
}

} // namespace

void display(void)
{
	if (spikeInspection.active) {
		displaySpikeInspection();
		return;
	}

	glClearColor(1.0, 1.0, 1.0, 1.0);  // background for rendering color coding and lighting

	glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

	set_view(GL_RENDER);
	set_scene(GL_RENDER, poly);

	//std::cout << "Display Called!" << std::endl;

	// Step 2: ellipse fits / aligned outlines
	if (align_view > 0 && !virion_set.virions.empty())
	{
		double R = poly->radius, cx = poly->center.entry[0], cy = poly->center.entry[1];
		double rmax = virion_set.maxRadius();
		if (align_view == 1)
		{
			int n = (int)virion_set.virions.size();
			int cols = (n <= 4) ? n : (n + 1) / 2;
			double cell = 1.9 * R / cols;
			virion_set.drawFits(cx, cy, cell, 0.46 * cell / rmax);
		}
		else if (align_view == 2)
			virion_set.drawAligned(cx, cy, 0.85 * R / rmax);
		else if (align_view == 3)
			drawShapeModel(shape_model, generated, cx, cy, 0.85 * R / rmax);
		else if (align_view == 5)
			drawVirionBody(virion_body, cx, cy, 0.85 * R / rmax, body_colormap, body_wireframe);
		else if (align_view == 6)
			drawDepthImage(virion_body, cx, cy, 0.85 * R / rmax);
		else
		{
			int n = (int)generated.size();
			int cols = (n <= 4) ? n : (n + 1) / 2;
			double cell = 1.9 * R / std::max(cols, 1);
			drawContourGrid(generated, cx, cy, cell, 0.46 * cell / rmax);
		}

		glFlush();
		glutSwapBuffers();
		glFinish();
		CHECK_GL_ERROR();
		return;
	}

	// Step 1: tracing view = cryo-EM image + outlines, nothing else
	if (trace_mode)
	{
		trace_image.draw();
		outlines.draw([](const icVector2& p) { return trace_image.imageToWorld(p); },
			9.0 * trace_image.worldPerPixel());

		glFlush();
		glutSwapBuffers();
		glFinish();
		CHECK_GL_ERROR();
		return;
	}

	switch (display_mode)
	{
	case 1:
		drawSolid(poly);
		break;
	case 2:
		drawWirefriame(poly);
		break;
	case 3:
		ibfv->drawIBFV();
		glutPostRedisplay();
		break;
	case 4:
	case 5:
	case 6:
	case 7:
	case 8:
	case 9:
		drawSolid(poly);
		break;
	default:
		break;
	}

	if (draw_stopo)
	{
		stopo->drawCriticalPoints(use_height);
		stopo->drawCritContours(use_height);
		stopo->drawSpacedContours(use_height);
		stopo->drawUserContour(use_height);
	}

	if (vtopo) {
		vtopo->lightLines = (display_mode != 3);
		vtopo->drawStreamlines();
	}

	if (draw_vtopo)
	{
		
		vtopo->drawSingulars();

	}

	// display selected elements
	drawSelectedQuad(poly);
	drawSelectedVertex(poly);

	glFlush();
	glutSwapBuffers();
	glFinish();

	CHECK_GL_ERROR();
}


/******************************************************************************
Step 1: list of images to trace, one outline file per image
******************************************************************************/

// data/cryoem/images.txt: one "<file> <nm per pixel>" per line, # for comments
void loadTraceList()
{
	trace_list.clear();
	std::ifstream in("data/cryoem/images.txt");
	std::string line;
	while (std::getline(in, line))
	{
		if (line.empty() || line[0] == '#') continue;
		std::istringstream ls(line);
		std::string file;
		double nm = 0.0;
		if (ls >> file)
		{
			ls >> nm;
			trace_list.push_back(std::make_pair("data/cryoem/" + file, nm));
		}
	}
	if (!trace_list.empty())
		std::cout << trace_list.size() << " images in data/cryoem/images.txt" << std::endl;
}

bool openTraceImage(const std::string& path)
{
	if (!trace_image.load(path.c_str()))
		return false;
	trace_image.place(poly->center.entry[0], poly->center.entry[1], 0.95 * poly->radius);

	outlines.clear();
	outlines.imagePath = path;
	outlines.nmPerPixel = 0.0;
	trace_index = -1;
	for (size_t i = 0; i < trace_list.size(); i++)
		if (trace_list[i].first == path)
		{
			trace_index = (int)i;
			outlines.nmPerPixel = trace_list[i].second;
		}

	outline_file = outlineFileFor(path);

	std::ifstream existing(outline_file);
	if (existing.good())
	{
		existing.close();
		double nm = outlines.nmPerPixel;
		outlines.load(outline_file);
		outlines.imagePath = path;
		if (outlines.nmPerPixel <= 0.0) outlines.nmPerPixel = nm;
	}

	std::cout << "Outlines file: " << outline_file;
	if (outlines.nmPerPixel > 0.0) std::cout << "  (" << outlines.nmPerPixel << " nm/pixel)";
	else std::cout << "  (scale not set: press m)";
	std::cout << std::endl;
	return true;
}

void switchTraceImage(int step)
{
	if (trace_list.empty())
	{
		std::cout << "No images listed in data/cryoem/images.txt" << std::endl;
		return;
	}
	if (outlines.closedCount() > 0 && !outline_file.empty())
		outlines.save(outline_file);

	int n = (int)trace_list.size();
	int next = (trace_index < 0) ? (step > 0 ? 0 : n - 1) : ((trace_index + step) % n + n) % n;
	std::cout << "\nImage " << (next + 1) << " of " << n << std::endl;
	openTraceImage(trace_list[next].first);
	glutPostRedisplay();
}

// data/cryoem/x.png -> data/cryoem/x_outlines.txt
std::string outlineFileFor(const std::string& path)
{
	size_t dot = path.find_last_of('.');
	size_t slash = path.find_last_of("/\\");
	std::string stem = (dot == std::string::npos || (slash != std::string::npos && dot < slash))
		? path : path.substr(0, dot);
	return stem + "_outlines.txt";
}

/******************************************************************************
Step 2: fit an ellipse to every traced virion and align them
******************************************************************************/

// Load every traced outline, fit, align and build the shape model (no printing)
bool loadVirions()
{
	// keep what is being traced right now
	if (outlines.closedCount() > 0 && !outline_file.empty())
		outlines.save(outline_file);

	if (trace_list.empty()) loadTraceList();
	std::vector<std::string> files;
	for (const auto& entry : trace_list)
	{
		std::string f = outlineFileFor(entry.first);
		std::ifstream test(f);
		if (test.good()) files.push_back(f);
	}
	if (virion_set.load(files) == 0)
	{
		std::cout << "No traced outlines found. Trace some first (keys o, b, w)." << std::endl;
		return false;
	}
	virion_set.fitAndAlign();

	// Step 3: statistics over the aligned outlines, then a first batch of new ones
	std::vector<std::vector<icVector2>> aligned;
	for (const TracedVirion& v : virion_set.virions) aligned.push_back(v.alignedOutline);
	shape_model.build(aligned);
	generateShapes();
	return true;
}

void showAlignment()
{
	if (!loadVirions())
	{
		align_view = 0;
		return;
	}
	virion_set.printTable();
	printShapeEvaluation();
}

void buildBody()
{
	if (virion_set.virions.empty()) return;
	if (body_source > (int)virion_set.virions.size()) body_source = 0;
	if (body_source == 0 && generated.empty()) generateShapes();
	const std::vector<icVector2>& outline = (body_source == 0)
		? generated[0] : virion_set.virions[body_source - 1].alignedOutline;
	virion_body = inflateOutline(outline, body_flatness);
	printBody(virion_body, body_source == 0 ? "generated outline #1"
		: virion_set.virions[body_source - 1].name, stdout);
}

void printBody(const VirionBody& b, const std::string& name, FILE* out)
{
	double area = b.mesh.area(), vol = b.mesh.volume();
	fprintf(out, "Step 4: 3D body from %s\n", name.c_str());
	fprintf(out, "  d1 = %.1f nm, d2 = %.1f nm, d3 = %.1f nm, EI = d2/d1 = %.3f, FI = d3/d2 = %.2f\n",
		b.d1, b.d2, b.d3, b.EI, b.FI);
	fprintf(out, "  mesh: %d vertices, %d triangles; surface %.0f nm^2, volume %.0f nm^3 (sphere of the same volume: d = %.1f nm)\n",
		(int)b.mesh.verts.size(), b.mesh.numTris(), area, vol, std::cbrt(6.0 * vol / 3.14159265358979));
}

// Key R: every number for the report in one file
void writeResults(const char* path)
{
	if (virion_set.virions.empty() && !loadVirions()) return;
	FILE* out = fopen(path, "w");
	if (!out)
	{
		std::cout << "Could not write " << path << std::endl;
		return;
	}
	time_t now = time(nullptr);
	char stamp[64];
	strftime(stamp, sizeof(stamp), "%Y-%m-%d %H:%M", localtime(&now));
	fprintf(out, "CS 553 term project results (%s)\n", stamp);
	fprintf(out, "Shape and spike visualization of SARS-CoV-2 (Nguyen et al., IEEE TVCG 2021)\n\n");

	fprintf(out, "== Data (Step 1)\n");
	fprintf(out, "%-18s %10s %8s %7s\n", "virion", "nm/pixel", "points", "spikes");
	int totalSpikes = 0;
	for (const TracedVirion& v : virion_set.virions)
	{
		fprintf(out, "%-18s %10.3f %8d %7d\n", v.name.c_str(), v.nmPerPixel, v.tracedPoints, (int)v.spikes.size());
		totalSpikes += (int)v.spikes.size();
	}
	fprintf(out, "%d virions, %d spikes marked (%.1f per virion)\n\n", (int)virion_set.virions.size(), totalSpikes,
		virion_set.virions.empty() ? 0.0 : (double)totalSpikes / virion_set.virions.size());

	fprintf(out, "== Settings\n");
	fprintf(out, "outlines resampled to 200 points; ellipse fit: Eq. 2, lambda = 0.01, 4 starting orientations\n");
	fprintf(out, "shape model: 3 augmented copies per outline, %d angles, 16 control points, Catmull-Rom; correlated variant rho = 0.8\n",
		shape_model.angles());
	fprintf(out, "inflation: 256 x 256 depth image, Gaussian radii 32,16,8,4,2,1 px (sigma = radius/2), peak scaled to 1, 5120-triangle sphere, FI = %.2f\n\n",
		body_flatness);

	fprintf(out, "== Step 2: ellipse fit\n");
	virion_set.printTable(out);

	fprintf(out, "== Step 3: shape model\n");
	printShapeEvaluation(out);

	fprintf(out, "== Step 4: 3D bodies (FI = %.2f)\n", body_flatness);
	for (const TracedVirion& v : virion_set.virions)
		printBody(inflateOutline(v.alignedOutline, body_flatness), v.name, out);
	const double rhos[] = { 0.0, 0.8 };
	const char* names[] = { "generated outline (paper sampling, seed 12345)", "generated outline (correlated 0.8, seed 12345)" };
	for (int m = 0; m < 2; m++)
	{
		std::mt19937 rng(12345);
		printBody(inflateOutline(shape_model.sample(rng, 16, 200, rhos[m]), body_flatness), names[m], out);
	}
	fclose(out);
	std::cout << "Saved all results to " << path << std::endl;
}

void generateShapes()
{
	generated.clear();
	for (int i = 0; i < num_generated; i++)
		generated.push_back(shape_model.sample(shape_rng, 16, 200, shape_correlation));
}

// Compare generated outlines with the traced ones by fitting ellipses to both
void printShapeEvaluation(FILE* out)
{
	auto stats = [](const std::vector<std::vector<icVector2>>& cs, double& meanD, double& sdD, double& meanEI)
	{
		double s = 0, s2 = 0, ei = 0;
		int n = 0;
		for (const auto& c : cs)
		{
			EllipseFit e = fitEllipse(c, 0.01, 1500);
			double d = e.a + e.b;
			s += d; s2 += d * d; ei += (e.a > 0 ? e.b / e.a : 0); n++;
		}
		meanD = n ? s / n : 0;
		sdD = (n > 1) ? std::sqrt(std::max(0.0, (s2 - n * meanD * meanD) / (n - 1))) : 0;
		meanEI = n ? ei / n : 0;
	};
	// roughness: RMS distance from the outline to its own fitted ellipse
	auto roughness = [](const std::vector<std::vector<icVector2>>& cs)
	{
		double s = 0;
		for (const auto& c : cs) s += fitEllipse(c, 0.01, 1500).rmsError;
		return cs.empty() ? 0.0 : s / cs.size();
	};
	std::vector<std::vector<icVector2>> inputs;
	for (const TracedVirion& v : virion_set.virions) inputs.push_back(v.alignedOutline);

	fprintf(out, "Step 3: shape model from %d outlines (%d with augmented copies), %d angles, 16 control points\n",
		(int)inputs.size(), (int)shape_model.augmented().size(), shape_model.angles());
	fprintf(out, "%-34s %9s %7s %7s %10s\n", "", "diameter", "sd", "b/a", "rough(nm)");
	double d, sd, ei;
	stats(inputs, d, sd, ei);
	fprintf(out, "%-34s %9.1f %7.1f %7.3f %10.2f\n", "traced (n = 7)", d, sd, ei, roughness(inputs));
	const double rhos[] = { 0.0, 0.8 };
	const char* names[] = { "generated, paper (n = 200)", "generated, correlated 0.8 (n = 200)" };
	for (int m = 0; m < 2; m++)
	{
		std::vector<std::vector<icVector2>> many;
		std::mt19937 rng(12345);
		for (int i = 0; i < 200; i++) many.push_back(shape_model.sample(rng, 16, 200, rhos[m]));
		stats(many, d, sd, ei);
		fprintf(out, "%-34s %9.1f %7.1f %7.3f %10.2f\n", names[m], d, sd, ei, roughness(many));
	}
	fprintf(out, "diameter = a + b of the fitted ellipse (nm); rough = RMS distance to that ellipse\n\n");
}
