#pragma once
#include "polyhedron.h"
#include "drawUtil.h"
#include <iostream>
#include <vector>
#include <functional>

// singularity types
enum class SINGULARITY_TYPE
{
	SINK,
	SOURCE,
	SADDLE,
	FOCUS,
	CENTER,
	DEGENERATE
};

const char* singularityName(SINGULARITY_TYPE type);

struct Singularity
{
	icVector2 loc;
	SINGULARITY_TYPE type = SINGULARITY_TYPE::DEGENERATE;

	// Jacobian at the singularity
	double jac[2][2] = { {0, 0}, {0, 0} };
	double det = 0, trace = 0, discriminant = 0;
	int quadIndex = -1;
};

struct Streamline
{
	PolyLine line;
	float R = 0, G = 0, B = 0;
	double width = 2.0;
};

class VectorTopology
{
private:

	// cell lookup
	std::vector<double> gridX, gridY;
	std::vector<Quad*> cellQuad;
	bool structured = false;
	double cellSize = 1.0;
	double maxSpeed = 0.0;
	void buildCellLookup();
	Quad* locateQuad(double x, double y);

	// streamlines
	std::vector<Streamline> userLines;
	std::vector<Streamline> separatrixLines;
	std::vector<Streamline> evenLines;

	std::vector<icVector2> trace(icVector2 seed, double dirSign, int ignoreSingular = -1,
		const std::function<bool(const icVector2&)>& stopFn = nullptr, int maxSteps = 4000);

	static PolyLine toPolyLine(const std::vector<icVector2>& pts);

	Polyhedron* m_poly;
	std::vector<Singularity> singulars;
	double sphereRadius = 0.15;
	int zeroCells = 0;

	int getSingularities(Quad* quad, std::vector<Singularity>& found);

	void getQuadValues(Quad* quad,
		double& x1, double& x2,
		double& y1, double& y2,
		icVector2& v11, icVector2& v12, icVector2& v21, icVector2& v22);

	std::vector<double> solveQuadratic(
		double a, double b, double c);

	static void classify(Singularity& singularity);

public:
	VectorTopology(Polyhedron* poly);
	~VectorTopology();

	void calcSingulars();

	void drawSingulars();

	const std::vector<Singularity>& getSingulars() const { return singulars; }

	bool sampleField(double x, double y, icVector2& v);

	bool addStreamline(double x, double y);
	void clearStreamlines();

	void computeSeparatrices();
	bool showSeparatrices = false;

	void computeEvenlySpaced(double dsepCells = 0.8);
	bool showEvenlySpaced = false;

	bool lightLines = false;
	void drawStreamlines();

};
