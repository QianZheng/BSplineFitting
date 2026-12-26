#include "cubic_b_spline.h"
#include <cmath>
#include <fstream>

#include <ANN/ANN.h>




static inline void get_segment_controls(
	const vector<Vector2d>& controls,
	int ki,
	const Vector2d*& p0,
	const Vector2d*& p1,
	const Vector2d*& p2,
	const Vector2d*& p3)
{
	const size_t n = controls.size();
	const size_t base = static_cast<size_t>(ki) % n;
	if (n >= 4)
	{
		const size_t i1 = (base + 1 < n) ? (base + 1) : 0;
		const size_t i2 = (i1 + 1 < n) ? (i1 + 1) : 0;
		const size_t i3 = (i2 + 1 < n) ? (i2 + 1) : 0;
		p0 = &controls[base];
		p1 = &controls[i1];
		p2 = &controls[i2];
		p3 = &controls[i3];
	}
	else
	{
		p0 = &controls[base];
		p1 = &controls[(base + 1) % n];
		p2 = &controls[(base + 2) % n];
		p3 = &controls[(base + 3) % n];
	}
}

void CubicBSplineCurve::setNewControl( const vector<Vector2d>& controlPs)
{
	clear();
	controls_ = controlPs;

	const size_t n = nb_control();
	if (n == 0)
	{
		return;
	}
	if (interal_ > 0.0)
	{
		positions_.reserve(n * (static_cast<size_t>(1.0f / interal_) + 2));
	}

	for (size_t i = 0; i < n; ++i)
	{
		const Vector2d* p0 = nullptr;
		const Vector2d* p1 = nullptr;
		const Vector2d* p2 = nullptr;
		const Vector2d* p3 = nullptr;
		get_segment_controls(controls_, static_cast<int>(i), p0, p1, p2, p3);

		const double a3x = (-p0->x() + 3.0 * p1->x() - 3.0 * p2->x() + p3->x()) / 6.0;
		const double a2x = 0.5 * (p0->x() - 2.0 * p1->x() + p2->x());
		const double a1x = 0.5 * (p2->x() - p0->x());
		const double a0x = (p0->x() + 4.0 * p1->x() + p2->x()) / 6.0;

		const double a3y = (-p0->y() + 3.0 * p1->y() - 3.0 * p2->y() + p3->y()) / 6.0;
		const double a2y = 0.5 * (p0->y() - 2.0 * p1->y() + p2->y());
		const double a1y = 0.5 * (p2->y() - p0->y());
		const double a0y = (p0->y() + 4.0 * p1->y() + p2->y()) / 6.0;

		for (double fj = 0; fj <= 1.0f; fj += interal_)
		{
			const double t2 = fj * fj;
			positions_.emplace_back(
				(a0x + fj * a1x) + t2 * (a2x + fj * a3x),
				(a0y + fj * a1y) + t2 * (a2y + fj * a3y));
		}
	}
}


//************************************
// Method:    getPos
// Returns:   Eigen::Vector2d
// Function:  公式B(t)的展开形式
// Time:      2014/08/05
// Author:    Qian
//************************************
Vector2d CubicBSplineCurve::getPos( const Parameter& para) const
{
	const Vector2d* p0 = nullptr;
	const Vector2d* p1 = nullptr;
	const Vector2d* p2 = nullptr;
	const Vector2d* p3 = nullptr;
	get_segment_controls(controls_, para.first, p0, p1, p2, p3);

	const double t = para.second;
	const double t2 = t * t;
	const double b0 = (1.0 - 3.0 * t) + t2 * (3.0 - t);
	const double b1 = 4.0 + t2 * (-6.0 + 3.0 * t);
	const double b2 = (1.0 + 3.0 * t) + t2 * (3.0 - 3.0 * t);
	const double b3 = t2 * t;

	return Vector2d(
		(b0 * p0->x() + b1 * p1->x() + b2 * p2->x() + b3 * p3->x()) / 6.0,
		(b0 * p0->y() + b1 * p1->y() + b2 * p2->y() + b3 * p3->y()) / 6.0);
}

Vector2d CubicBSplineCurve::getFirstDiff(const Parameter& para) const
{
	const Vector2d* p0 = nullptr;
	const Vector2d* p1 = nullptr;
	const Vector2d* p2 = nullptr;
	const Vector2d* p3 = nullptr;
	get_segment_controls(controls_, para.first, p0, p1, p2, p3);

	const double t = para.second;
	const double t2 = t * t;
	const double d0 = -0.5 * t2 + t - 0.5;
	const double d1 = 1.5 * t2 - 2.0 * t;
	const double d2 = -1.5 * t2 + t + 0.5;
	const double d3 = 0.5 * t2;

	return Vector2d(
		d0 * p0->x() + d1 * p1->x() + d2 * p2->x() + d3 * p3->x(),
		d0 * p0->y() + d1 * p1->y() + d2 * p2->y() + d3 * p3->y());
}


Vector2d CubicBSplineCurve::getSecondDiff( const Parameter& para ) const
{
	const Vector2d* p0 = nullptr;
	const Vector2d* p1 = nullptr;
	const Vector2d* p2 = nullptr;
	const Vector2d* p3 = nullptr;
	get_segment_controls(controls_, para.first, p0, p1, p2, p3);

	const double t = para.second;
	const double s0 = 1.0 - t;
	const double s1 = 3.0 * t - 2.0;
	const double s2 = 1.0 - 3.0 * t;
	const double s3 = t;

	return Vector2d(
		s0 * p0->x() + s1 * p1->x() + s2 * p2->x() + s3 * p3->x(),
		s0 * p0->y() + s1 * p1->y() + s2 * p2->y() + s3 * p3->y());
}


// Refer: http://en.wikipedia.org/wiki/Curvature
double  CubicBSplineCurve::getCurvature(const Parameter& para)  const
{
	const Vector2d* p0 = nullptr;
	const Vector2d* p1 = nullptr;
	const Vector2d* p2 = nullptr;
	const Vector2d* p3 = nullptr;
	get_segment_controls(controls_, para.first, p0, p1, p2, p3);

	const double t = para.second;
	const double t2 = t * t;
	const double d0 = -0.5 * t2 + t - 0.5;
	const double d1 = 1.5 * t2 - 2.0 * t;
	const double d2 = -1.5 * t2 + t + 0.5;
	const double d3 = 0.5 * t2;
	const double fpx = d0 * p0->x() + d1 * p1->x() + d2 * p2->x() + d3 * p3->x();
	const double fpy = d0 * p0->y() + d1 * p1->y() + d2 * p2->y() + d3 * p3->y();

	const double s0 = 1.0 - t;
	const double s1 = 3.0 * t - 2.0;
	const double s2 = 1.0 - 3.0 * t;
	const double s3 = t;
	const double spx = s0 * p0->x() + s1 * p1->x() + s2 * p2->x() + s3 * p3->x();
	const double spy = s0 * p0->y() + s1 * p1->y() + s2 * p2->y() + s3 * p3->y();

	const double n2 = fpx * fpx + fpy * fpy;
	return std::fabs(fpx * spy - spx * fpy) / (n2 * std::sqrt(n2));
}



Vector2d CubicBSplineCurve::getTangent( const Parameter &para ) const
{
	Vector2d p = getFirstDiff(para);
	return p.normalized();

}

Vector2d CubicBSplineCurve::getNormal( const Parameter &para ) const
{
	Vector2d v = getTangent( para );
	return Vector2d( -v.y(), v.x() );

}


Vector2d CubicBSplineCurve::getCurvCenter( const Parameter &para) const
{
	const Vector2d* p0 = nullptr;
	const Vector2d* p1 = nullptr;
	const Vector2d* p2 = nullptr;
	const Vector2d* p3 = nullptr;
	get_segment_controls(controls_, para.first, p0, p1, p2, p3);

	const double t = para.second;
	const double t2 = t * t;
	const double b0 = (1.0 - 3.0 * t) + t2 * (3.0 - t);
	const double b1 = 4.0 + t2 * (-6.0 + 3.0 * t);
	const double b2 = (1.0 + 3.0 * t) + t2 * (3.0 - 3.0 * t);
	const double b3 = t2 * t;
	const double px = (b0 * p0->x() + b1 * p1->x() + b2 * p2->x() + b3 * p3->x()) / 6.0;
	const double py = (b0 * p0->y() + b1 * p1->y() + b2 * p2->y() + b3 * p3->y()) / 6.0;

	const double d0 = -0.5 * t2 + t - 0.5;
	const double d1 = 1.5 * t2 - 2.0 * t;
	const double d2 = -1.5 * t2 + t + 0.5;
	const double d3 = 0.5 * t2;
	const double fdx = d0 * p0->x() + d1 * p1->x() + d2 * p2->x() + d3 * p3->x();
	const double fdy = d0 * p0->y() + d1 * p1->y() + d2 * p2->y() + d3 * p3->y();

	const double s0 = 1.0 - t;
	const double s1 = 3.0 * t - 2.0;
	const double s2 = 1.0 - 3.0 * t;
	const double s3 = t;
	const double sdx = s0 * p0->x() + s1 * p1->x() + s2 * p2->x() + s3 * p3->x();
	const double sdy = s0 * p0->y() + s1 * p1->y() + s2 * p2->y() + s3 * p3->y();

	const double n2 = fdx * fdx + fdy * fdy;
	const double p2_denom = sdy * fdx - sdx * fdy;
	const double alpha = px - (n2 * fdy) / p2_denom;
	const double beta = py + (n2 * fdx) / p2_denom;

	return Vector2d(alpha, beta);
}


double CubicBSplineCurve::findFootPrint(const vector<Vector2d>& givepoints, 
									   vector<Parameter>& footPrints) const
{
	footPrints.clear();
	footPrints.resize( givepoints.size(), Parameter(0,0.0) );

	int iKNei = 1;
	int iDim = 2;
	size_t iNPts = positions_.size();
	double eps = 0;

	ANNpointArray dataPts = annAllocPts(iNPts, iDim); // allocate data points; // data points
	ANNpoint queryPt = annAllocPt(iDim);  // allocate query point

	ANNidxArray nnIdx = new ANNidx[iKNei]; // allocate near neigh indices
	ANNdistArray dists = new ANNdist[iKNei]; // allocate near neighbor dists

	for( int i = 0; i!= iNPts; ++i) {
		dataPts[i][0] = positions_[i].x();
		dataPts[i][1] = positions_[i].y();
	}
	ANNkd_tree* kdTree = new ANNkd_tree( // build search structure
		dataPts, // the data points
		iNPts, // number of points
		iDim);

	double squareSum = 0.0;
	for( int i = 0 ;i!= (int)givepoints.size(); ++i) {	
		queryPt[0] = givepoints[i].x();
		queryPt[1] = givepoints[i].y();
		kdTree->annkSearch( // search
			queryPt, // query point
			iKNei, // number of near neighbors
			nnIdx, // nearest neighbors (returned)
			dists, // distance (returned)
			eps); // error bound
		squareSum += dists[0];
		footPrints[i] =  getPara(nnIdx[0]) ;
	}
	
	delete[] nnIdx;
	delete[] dists;
	delete kdTree;
	annClose(); // done with ANN

	return squareSum;
}


CubicBSplineCurve::Parameter CubicBSplineCurve::getPara( int index ) const
{
	int num = (int)( positions_.size()/controls_.size());
	int ki = index/num;
	double tf = interal_*( index - ki*num );
	return make_pair( ki, tf);
}



VectorXd CubicBSplineCurve::getCoffe( const Parameter& para) const
{
	const size_t n = nb_control();
	const size_t ki = static_cast<size_t>(para.first) % n;
	const double t = para.second;
	const double t2 = t * t;

	const double b0 = ((1.0 - 3.0 * t) + t2 * (3.0 - t)) / 6.0;
	const double b1 = (4.0 + t2 * (-6.0 + 3.0 * t)) / 6.0;
	const double b2 = ((1.0 + 3.0 * t) + t2 * (3.0 - 3.0 * t)) / 6.0;
	const double b3 = (t2 * t) / 6.0;

	VectorXd newv = VectorXd::Zero(n);
	if (n >= 4)
	{
		const size_t i1 = (ki + 1 < n) ? (ki + 1) : 0;
		const size_t i2 = (i1 + 1 < n) ? (i1 + 1) : 0;
		const size_t i3 = (i2 + 1 < n) ? (i2 + 1) : 0;
		newv[ki] = b0;
		newv[i1] = b1;
		newv[i2] = b2;
		newv[i3] = b3;
	}
	else
	{
		newv[ki] = b0;
		newv[(ki + 1) % n] = b1;
		newv[(ki + 2) % n] = b2;
		newv[(ki + 3) % n] = b3;
	}
	return newv;
}


//temporary solution 
bool CubicBSplineCurve::checkSameSide(Vector2d p1, Vector2d p2 , Vector2d neip)
{
	Vector2d v1 = p2 - neip;
	Vector2d v2 = p1 - neip;
	bool b = true;

	if( v1.x()*v2.x() + v1.y()*v2.y() < 0)
	{
		b = false;
	}

	return  b; 
}



bool CubicBSplineCurve::checkInside(Vector2d p)
{
	int strip = 0.02/interal_;
	int    wn = 0;    // the winding number counter
	// loop through all edges of the polygon
	for (int i=0; i< (int)positions_.size(); i+=strip) 
	{   
		int j = (i+strip)/(int)positions_.size();
		// edge from V[i] to V[j]
		if (positions_[i].y() <= p.y() ) {       
			// start y <= P.y
			if ( positions_[j].y() > p.y() )      // an upward crossing
				if (isLeft( positions_[i], positions_[j], p) > 0)  // P left of edge
					++wn;            // have a valid up intersect
		}
		else {                       // start y > P.y (no test needed)
			if ( positions_[j].y() <= p.y())     // a downward crossing
				if ( isLeft( positions_[i], positions_[j], p) <0 ) // P right of edge
					--wn;            // have a valid down intersect
		}
	}
	if(wn == 0) 
		return false;
	else   
		return true; 

}

int CubicBSplineCurve::isLeft( Vector2d p0, Vector2d p1, Vector2d p2)
{
	return ( (p1.x() - p0.x()) * (p2.y() - p0.y())
		- (p2.x() - p0.x()) * (p1.y() - p0.y()) );
}



MatrixXd CubicBSplineCurve::getSIntegralSq()
{
	// compute P"(t)
	int controlNum  = nb_control();
	MatrixXd pm(2*controlNum, 2*controlNum);
	pm.setZero();

	Matrix2d tIntergrated;
	tIntergrated << 1/3.0, 1/2.0, 1/2.0, 1.0;
	Matrix2d tm;
	tm << 6, 0, 0, 2;


	Eigen::Matrix<double, 2, 4> cm;
	cm << -1, 3, -3, 1,
		3, -6, 3, 0;
	cm = cm/6.0;


	Matrix4d coffm = cm.transpose()*tm.transpose()*tIntergrated*tm*cm; 
	for( int i = 0; i < controlNum; i++)
	{
		for( int j = 0; j < 4; j++)
		{
			for( int n = 0; n < 4; n++)
			{
				int kj = ( i+j ) % controlNum;
				int kn = (i+n) % controlNum;
				pm(kj,kn) += coffm(j,n);
				pm(controlNum+kj,controlNum+kn) += coffm(j,n);
			}
		}
	}
	return pm;
}


MatrixXd CubicBSplineCurve::getFIntegralSq()
{
	// compute P"(t)
	size_t controlNum  = nb_control();
	MatrixXd pm(2*controlNum, 2*controlNum);
	pm.setZero();


	Matrix3d tIntergrated;
	tIntergrated << 1/5.0 , 1/4.0, 1/3.0,
		1/4.0, 1/3.0, 1/2.0,
		1/3.0, 1/2.0, 1/1.0;

	Eigen::Matrix<double, 3, 4> cm;
	cm << -1, 3, -3, 1,
		3, -6, 3, 0,
		-3, 0, 3, 0;
	cm = cm/6.0;

	Matrix3d tm;
	tm << 3, 0, 0, 0,2, 0, 0, 0,1;

	Matrix4d coffm = cm.transpose()*tm.transpose()*tIntergrated*tm*cm; 
	for( int i = 0; i < controlNum; i++)
	{
		for( int j = 0; j < 4; j++)
		{
			for( int n = 0; n < 4; n++)
			{
				int kj = ( i+j ) % controlNum;
				int kn = (i+n) % controlNum;
				pm(kj,kn) += coffm(j,n);
				pm(controlNum+kj,controlNum+kn) += coffm(j,n);
			}
		}
	}
	return pm;

}
