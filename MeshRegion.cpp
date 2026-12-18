#include "MeshRegion.h"
#include "util.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

MeshRegion::MeshRegion(std::string name, double tolerance) {
  m_name = name;
  m_tolerance = tolerance;
}

MeshRegion::MeshRegion(std::string name, std::vector<std::vector<double>> &p,
                       bool sort, double tolerance) {
  m_name = name;
  m_tolerance = tolerance;
  int n = p.size();
  if (n < 3 || n > 4) {
    std::cout << "error: illegal call of MeshRegion using points." << std::endl;
    return;
  }
  std::vector<int> cell, ptsvec;
  std::vector<double> cangle;
  int maxindex, minabsindex;
  for (int i = 0; i < n; ++i) {
    m_pts.push_back(p[i]);
    std::vector<int> e;
    e.push_back(i);
    e.push_back((i + 1) % n);
    m_edges.push_back(e);
    ptsvec.push_back(i);
  }
  CalculateCosAngle(ptsvec, cangle, maxindex, minabsindex);
  if (!sort)
    minabsindex = 0;
  for (int j = minabsindex; j < n + minabsindex; ++j) {
    cell.push_back(j % n);
  }
  m_cells.push_back(cell);
  ResetBndPts();
}

void MeshRegion::transform(std::vector<double> &p, double AoA, double x0,
                           double y0) {
  double x = p[0], y = p[1];
  p[0] = x * cos(AoA) + y * sin(AoA) + x0;
  p[1] = -x * sin(AoA) + y * cos(AoA) + y0;
}

void MeshRegion::transformation(double AoA, double x0, double y0) {
  for (int i = 0; i < m_pts.size(); ++i) {
    std::vector<double> p = m_pts[i];
    transform(p, AoA, x0, y0);
    m_pts[i][0] = p[0];
    m_pts[i][1] = p[1];
  }
}

std::vector<double> MeshRegion::getLineFromVertex(std::vector<double> A,
                                                  std::vector<double> B) {
  std::vector<double> l;
  l.push_back(-(A[1] - B[1]));
  l.push_back((A[0] - B[0]));
  l.push_back(A[0] * B[1] - A[1] * B[0]);
  return l;
}
std::vector<double> MeshRegion::intersection(std::vector<double> l0,
                                             std::vector<double> l1) {
  // line = (a,b,c), a x + b y = c
  std::vector<double> res;
  double Jac = l0[0] * l1[1] - l0[1] * l1[0];
  if (fabs(Jac) < m_tolerance) {
    std::cout << "Error in region " << m_name
              << ", lines in parallel have no intersection" << std::endl;
  }
  res.push_back((l0[2] * l1[1] - l0[1] * l1[2]) / Jac);
  res.push_back((l0[0] * l1[2] - l0[2] * l1[0]) / Jac);
  return res;
}

int MeshRegion::loadFromXml(std::string filename, std::string bodytype) {
  std::map<int, int> ptsmap, edgemap;
  tinyxml2::XMLDocument doc;
  if (doc.LoadFile(filename.c_str()) != tinyxml2::XML_SUCCESS)
    return -1;
  auto root = doc.FirstChildElement("NEKTAR");
  auto geometry = root ? root->FirstChildElement("GEOMETRY") : nullptr;
  if (!geometry || !geometry->FirstChildElement("VERTEX") ||
      !geometry->FirstChildElement("EDGE") || !geometry->FirstChildElement("ELEMENT"))
    return -2;
  MeshRegion mesh(m_name, m_tolerance);
  if (!mesh.XmlLoadModifyPts(doc, bodytype, ptsmap) ||
      !mesh.XmlLoadEdge(doc, ptsmap, edgemap) ||
      !mesh.XmlLoadElement(doc, edgemap))
    return -3;
  return finishImport(mesh);
}

bool MeshRegion::XmlLoadModifyPts(tinyxml2::XMLDocument &doc,
                                  std::string bodytype,
                                  std::map<int, int> &ptsmap) {
  tinyxml2::XMLElement *ptsEle = doc.FirstChildElement("NEKTAR")
                                     ->FirstChildElement("GEOMETRY")
                                     ->FirstChildElement("VERTEX")
                                     ->FirstChildElement();
  while (ptsEle != nullptr) {
    if (!ptsEle->GetText())
      return false;
    int id = ptsEle->IntAttribute("ID");
    const char *pstr = ptsEle->GetText();
    std::vector<double> p;
    if (!ptsmap.emplace(id, m_pts.size()).second)
      return false;
    parserDouble(pstr, p);
    if (p.size() < 2)
      return false;
    p.resize(3);
    p[2] = 0.;
    m_pts.push_back(p);
    ptsEle = ptsEle->NextSiblingElement();
    if (ptsEle == nullptr)
      std::cout << "read pts " << m_pts.size() << std::endl;
  }
  return !m_pts.empty();
}

bool MeshRegion::XmlLoadEdge(tinyxml2::XMLDocument &doc,
                             std::map<int, int> &ptsmap,
                             std::map<int, int> &edgemap) {
  tinyxml2::XMLElement *edgeEle = doc.FirstChildElement("NEKTAR")
                                      ->FirstChildElement("GEOMETRY")
                                      ->FirstChildElement("EDGE")
                                      ->FirstChildElement();
  while (edgeEle != nullptr) {
    if (!edgeEle->GetText())
      return false;
    int id = edgeEle->IntAttribute("ID");
    const char *estr = edgeEle->GetText();
    std::vector<int> e;
    parserUInt(estr, e);
    if (e.size() != 2 || e[0] == e[1] || !ptsmap.count(e[0]) || !ptsmap.count(e[1]))
      return false;
    if (!edgemap.emplace(id, m_edges.size()).second)
      return false;
    for (size_t i = 0; i < e.size(); ++i) {
      e[i] = ptsmap[e[i]];
    }
    m_edges.push_back(e);
    edgeEle = edgeEle->NextSiblingElement();
    if (edgeEle == nullptr)
      std::cout << "read edge " << m_edges.size() << std::endl;
  }
  return !m_edges.empty();
}

bool MeshRegion::XmlLoadElement(tinyxml2::XMLDocument &doc,
                                std::map<int, int> &edgemap) {
  tinyxml2::XMLElement *faceEle = doc.FirstChildElement("NEKTAR")
                                      ->FirstChildElement("GEOMETRY")
                                      ->FirstChildElement("ELEMENT")
                                      ->FirstChildElement();
  while (faceEle != nullptr) {
    if (!faceEle->GetText())
      return false;
    const char *fstr = faceEle->GetText();
    std::vector<int> f;
    parserUInt(fstr, f);
    if (f.size() != 3 && f.size() != 4)
      return false;
    for (size_t i = 0; i < f.size(); ++i) {
      if (!edgemap.count(f[i]))
        return false;
      f[i] = edgemap[f[i]];
    }
    m_cells.push_back(f);
    faceEle = faceEle->NextSiblingElement();
    if (faceEle == nullptr)
      std::cout << "read face " << m_cells.size() << std::endl;
  }
  return !m_cells.empty();
}

int MeshRegion::loadFromMsh(std::string filename, double maxInnerAngle) {
  std::ifstream inxml(filename.c_str());
  if (!inxml.is_open())
    return -1;
  MeshRegion mesh(m_name, m_tolerance);
  bool msh41 = false;
  std::string section;
  while (std::getline(inxml, section)) {
    if (!section.empty() && section.back() == '\r')
      section.pop_back();
    if (section == "$MeshFormat") {
      std::string version;
      int binary, dataSize;
      if (!(inxml >> version >> binary >> dataSize) || binary != 0)
        return -2;
      msh41 = version == "4.1";
      if (!msh41 && version[0] > '3')
        return -2;
    } else if (section == "$Nodes") {
      if (msh41) {
        if (!mesh.loadNodes41(inxml))
          return -3;
      } else {
        int nNode;
        if (!(inxml >> nNode))
          return -3;
        inxml.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
        if (!mesh.loadNode(inxml, nNode))
          return -3;
      }
    } else if (section == "$Elements") {
      if (msh41) {
        if (!mesh.loadElements41(inxml, maxInnerAngle))
          return -3;
      } else {
        int nElem;
        if (!(inxml >> nElem))
          return -3;
        inxml.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
        if (!mesh.loadElements(inxml, nElem, maxInnerAngle))
          return -3;
      }
    }
  }
  if (mesh.m_cells.empty() || inxml.bad())
    return -3;
  return finishImport(mesh);
}

int MeshRegion::finishImport(MeshRegion &mesh) {
  try {
    mesh.ResetBndPts();
  } catch (const std::runtime_error &error) {
    std::cerr << error.what() << std::endl;
    return -3;
  }
  mesh.FixMesh();
  mesh.rebuildEdgesIndex();
  // Only replace the current mesh after a successful import.
  *this = std::move(mesh);
  return 0;
}

bool MeshRegion::loadNodes41(std::istream &in) {
  int blocks, remaining;
  long long minTag, maxTag;
  if (!(in >> blocks >> remaining >> minTag >> maxTag) || blocks < 0)
    return false;
  for (int b = 0; b < blocks; ++b) {
    int dim, entity, parametric, count;
    if (!(in >> dim >> entity >> parametric >> count) || dim < 0 || dim > 3 ||
        count < 0 || count > remaining)
      return false;
    remaining -= count;
    // Each block lists all node tags before the coordinates in the same order.
    const int first = m_pts.size();
    for (int i = 0; i < count; ++i) {
      long long tag;
      if (!(in >> tag) || tag <= 0 || !m_pIDf2s.emplace(tag, first + i).second)
        return false;
    }
    for (int i = 0; i < count; ++i) {
      double x, y, z, param;
      if (!(in >> x >> y >> z))
        return false;
      if (parametric)
        for (int k = 0; k < dim; ++k)
          if (!(in >> param))
            return false;
      m_pts.push_back({x, y});
    }
  }
  std::string end;
  return remaining == 0 && (in >> end) && end == "$EndNodes";
}

bool MeshRegion::loadElements41(std::istream &in, double maxInnerAngle) {
  int blocks, remaining;
  long long minTag, maxTag;
  if (!(in >> blocks >> remaining >> minTag >> maxTag) || blocks < 0)
    return false;
  for (int b = 0; b < blocks; ++b) {
    int dim, entity, type, count;
    if (!(in >> dim >> entity >> type >> count) || count < 0 || count > remaining)
      return false;
    remaining -= count;
    for (int i = 0; i < count; ++i) {
      long long elementTag;
      if (!(in >> elementTag))
        return false;
      if (dim != 2 || (type != TRIGELEMENT && type != QUADELEMENT)) {
        in.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
        continue;
      }
      if (!loadCell(in, type, maxInnerAngle))
        return false;
    }
  }
  std::string end;
  return remaining == 0 && (in >> end) && end == "$EndElements";
}

int MeshRegion::ResetBndPts() {
  m_bndPts.clear();
  extractBoundaryPoints();
  for (int i = 0; i < m_unSharedPts.size(); ++i) {
    for (int j = 0; j < m_unSharedPts[i].size(); ++j) {
      m_bndPts.insert(m_unSharedPts[i][j]);
    }
  }
  return 0;
}

bool MeshRegion::loadNode(std::istream &in, int count) {
  for (int i = 0; i < count; ++i) {
    long long tag;
    double x, y, z;
    if (!(in >> tag >> x >> y >> z) || tag <= 0 ||
        !m_pIDf2s.emplace(tag, m_pts.size()).second)
      return false;
    m_pts.push_back({x, y});
  }
  std::string end;
  return count >= 0 && (in >> end) && end == "$EndNodes";
}

bool MeshRegion::loadElements(std::istream &in, int count, double maxInnerAngle) {
  std::string line;
  for (int i = 0; i < count; ++i) {
    if (!std::getline(in, line))
      return false;
    std::istringstream row(line);
    long long id, tag;
    int type, nTags;
    if (!(row >> id >> type >> nTags) || nTags < 0)
      return false;
    if (type != TRIGELEMENT && type != QUADELEMENT)
      continue;
    // Partitioned MSH2 elements can have more than two tags.
    for (int j = 0; j < nTags; ++j)
      if (!(row >> tag))
        return false;
    if (!loadCell(row, type, maxInnerAngle))
      return false;
  }
  std::string end;
  return count >= 0 && (in >> end) && end == "$EndElements";
}

bool MeshRegion::loadCell(std::istream &in, int type, double maxInnerAngle) {
  std::vector<int> points(type == TRIGELEMENT ? 3 : 4);
  for (auto it = points.rbegin(); it != points.rend(); ++it) {
    long long tag;
    if (!(in >> tag))
      return false;
    auto node = m_pIDf2s.find(tag);
    if (node == m_pIDf2s.end())
      return false;
    *it = node->second;
  }
  if (std::set<int>(points.begin(), points.end()).size() != points.size())
    return false;
  AddSplitElemens(points, maxInnerAngle);
  return true;
}

void MeshRegion::CalculateCosAngle(std::vector<int> pts,
                                   std::vector<double> &cangle, int &minc,
                                   int &minabs) {
  double mincangle = 1E21;
  double minabscangle = 1E21;
  int n = pts.size();
  cangle = std::vector<double>(n);
  for (int i = 0; i < n; ++i) {
    double xm1 = m_pts[pts[(i + n - 1) % n]][0];
    double ym1 = m_pts[pts[(i + n - 1) % n]][1];
    double x = m_pts[pts[(i) % n]][0];
    double y = m_pts[pts[(i) % n]][1];
    double xp1 = m_pts[pts[(i + 1) % n]][0];
    double yp1 = m_pts[pts[(i + 1) % n]][1];
    double nmx =
        (xm1 - x) / sqrt((x - xm1) * (x - xm1) + (y - ym1) * (y - ym1));
    double nmy =
        (ym1 - y) / sqrt((x - xm1) * (x - xm1) + (y - ym1) * (y - ym1));
    double npx =
        (xp1 - x) / sqrt((xp1 - x) * (xp1 - x) + (yp1 - y) * (yp1 - y));
    double npy =
        (yp1 - y) / sqrt((xp1 - x) * (xp1 - x) + (yp1 - y) * (yp1 - y));
    cangle[i] = nmx * npx + nmy * npy;
    if (cangle[i] < mincangle) {
      mincangle = cangle[i];
      minc = i;
    }
    if (fabs(cangle[i]) < minabscangle) {
      minabscangle = fabs(cangle[i]);
      minabs = i;
    }
  }
}

int MeshRegion::AddSplitElemens(std::vector<int> pts, double maxInnerAngle) {
  std::vector<double> cangle;
  int minindex, minabsindex;
  CalculateCosAngle(pts, cangle, minindex, minabsindex);
  std::vector<std::vector<int>> ptsvec;
  int n = pts.size();
  if (n == 4 && cos(maxInnerAngle) < 0 &&
      cangle[minindex] < cos(maxInnerAngle)) {
    std::vector<int> p1;
    std::vector<int> p2;
    for (int i = 0; i < 3; ++i) {
      p1.push_back(pts[(minindex + i) % n]);
      p2.push_back(pts[(minindex + i + 2) % n]);
    }
    ptsvec.push_back(p1);
    ptsvec.push_back(p2);
  } else {
    ptsvec.push_back(pts);
  }
  for (int i = 0; i < ptsvec.size(); ++i) {
    std::vector<int> cell;
    n = ptsvec[i].size();
    CalculateCosAngle(ptsvec[i], cangle, minindex, minabsindex);
    for (int j = minabsindex; j < n + minabsindex; ++j) {
      std::set<int> p;
      std::vector<int> pv;
      p.insert(ptsvec[i][j % n]);
      p.insert(ptsvec[i][(j + 1) % n]);
      pv.push_back(ptsvec[i][j % n]);
      pv.push_back(ptsvec[i][(j + 1) % n]);
      if (m_edgesIndex.find(p) == m_edgesIndex.end()) {
        m_edgesIndex[p] = m_edges.size();
        m_edges.push_back(pv);
      }
      cell.push_back(m_edgesIndex[p]);
    }
    m_cells.push_back(cell);
  }
  return ptsvec.size();
}

bool MeshRegion::consistancyCheck(MeshRegion m) {
  int tmp;
  std::vector<std::vector<int>> pts = m.extractBoundaryPoints();
  for (int i = 0; i < pts.size(); ++i) {
    bool exist = pointIsExist(m.m_pts[pts[i][0]], tmp);
    for (int j = 1; j < pts[i].size(); ++j)
      if (exist != pointIsExist(m.m_pts[pts[i][j]], tmp)) {
        std::cout << "Error: between regions " << m_name << " and " << m.m_name
                  << ", mismatch points (" << m.m_pts[pts[i][j]][0] << ", "
                  << m.m_pts[pts[i][j]][1] << "),\n";
        return false;
      }
  }
  return true;
}

bool MeshRegion::consistancyCheck(std::vector<std::vector<double>> &pts) {
  if (m_bndPts.size() != pts.size())
    return false;
  int tmp;
  for (auto p : pts) {
    if (!pointIsExist(p, tmp))
      return false;
  }
  return true;
}

void MeshRegion::sortCellFromQtoT() {
  std::vector<std::vector<int>> tmpcells;
  for (int i = 0; i < m_cells.size(); ++i) {
    if (m_cells[i].size() == 4)
      tmpcells.push_back(m_cells[i]);
  }
  for (int i = 0; i < m_cells.size(); ++i) {
    if (m_cells[i].size() == 3)
      tmpcells.push_back(m_cells[i]);
  }
  m_cells = tmpcells;
}

int MeshRegion::getCellsNumber() { return m_cells.size(); }

void MeshRegion::rebuildEdgesIndex() {
  m_edgesIndex.clear();
  for (int i = 0; i < m_edges.size(); ++i) {
    std::set<int> p;
    p.insert(m_edges[i][0]);
    p.insert(m_edges[i][1]);
    m_edgesIndex[p] = i;
  }
}

/***
 * Find all boundary points and split them based-on conectivity
 ***/
std::vector<std::vector<int>> MeshRegion::extractBoundaryPoints() {
  m_unSharedPts.clear();
  m_unSharedPtsSet.clear();
  std::vector<int> edgeCount(m_edges.size(), 0);
  for (int i = 0; i < m_cells.size(); ++i) {
    for (int k = 0; k < m_cells[i].size(); ++k) {
      edgeCount.at(m_cells[i][k]) += 1;
    }
  }
  std::map<int, std::vector<int>> ptsToUnSharedEdges;
  std::set<int> pts;
  for (int i = 0; i < edgeCount.size(); ++i) {
    if (1 == edgeCount[i]) {
      ptsToUnSharedEdges[m_edges[i][0]].push_back(i);
      ptsToUnSharedEdges[m_edges[i][1]].push_back(i);
      pts.insert(m_edges[i][0]);
      pts.insert(m_edges[i][1]);
    } else {
      if (edgeCount[i] > 2)
        throw std::runtime_error(m_name + ": non-manifold edge " + std::to_string(i));
      if (edgeCount[i] == 0)
        std::cout << "Warning: in region " << m_name << ", edge " << i
                  << ", times used by cells " << edgeCount[i] << std::endl;
    }
  }
  for (auto it = ptsToUnSharedEdges.begin(); it != ptsToUnSharedEdges.end();
       ++it) {
    if (it->second.size() != 2)
      throw std::runtime_error(m_name + ": expected two boundary edges at point " +
                               std::to_string(it->first) + ", found " +
                               std::to_string(it->second.size()));
  }
  // std::cout << "Extract " << pts.size() << " points on the boundary in region
  // " << m_name << std::endl;
  int ptsIndex = -1;
  int nbnds = -1;
  while (pts.size() > 0) {
    if (ptsIndex == -1) {
      ptsIndex = *(pts.begin());
      std::vector<int> b0;
      std::set<int> bs0;
      b0.push_back(ptsIndex);
      bs0.insert(ptsIndex);
      m_unSharedPts.push_back(b0);
      m_unSharedPtsSet.push_back(bs0);
      nbnds++;
      pts.erase(ptsIndex);
    } else {
      int tmpindex;
      if (ptsIndex != m_edges[ptsToUnSharedEdges[ptsIndex][0]][0]) {
        tmpindex = m_edges[ptsToUnSharedEdges[ptsIndex][0]][0];
      } else {
        tmpindex = m_edges[ptsToUnSharedEdges[ptsIndex][0]][1];
      }
      if (m_unSharedPtsSet[nbnds].find(tmpindex) ==
          m_unSharedPtsSet[nbnds].end()) {
        m_unSharedPts[nbnds].push_back(tmpindex);
        m_unSharedPtsSet[nbnds].insert(tmpindex);
        pts.erase(tmpindex);
        ptsIndex = tmpindex;
        continue;
      }
      if (ptsIndex != m_edges[ptsToUnSharedEdges[ptsIndex][1]][0]) {
        tmpindex = m_edges[ptsToUnSharedEdges[ptsIndex][1]][0];
      } else {
        tmpindex = m_edges[ptsToUnSharedEdges[ptsIndex][1]][1];
      }
      if (m_unSharedPtsSet[nbnds].find(tmpindex) ==
          m_unSharedPtsSet[nbnds].end()) {
        m_unSharedPts[nbnds].push_back(tmpindex);
        m_unSharedPtsSet[nbnds].insert(tmpindex);
        pts.erase(tmpindex);
        ptsIndex = tmpindex;
        continue;
      }
      ptsIndex = -1;
    }
  }
  // std::cout << "Extract " << m_unSharedPts.size() << " unconnected boundaries
  // in region " << m_name << std::endl;
  return m_unSharedPts;
}

int MeshRegion::pointIsExist(std::vector<double> p, int &pId) {
  for (auto it = m_bndPts.begin(); it != m_bndPts.end(); ++it) {
    pId = *it;
    if (0.5 * (fabs(m_pts[pId][0] - p[0]) + fabs(m_pts[pId][1] - p[1])) <
        m_tolerance) {
      return 1;
    }
  }
  return 0;
}

void MeshRegion::CheckMesh(double angle) {
  // check points
  std::vector<int> ptsc(m_pts.size(), 0);
  for (size_t i = 0; i < m_edges.size(); ++i) {
    std::vector<int> e = m_edges[i];
    ++ptsc.at(e[0]);
    ++ptsc.at(e[1]);
  }
  int isolatePoints = 0;
  for (size_t i = 0; i < ptsc.size(); ++i) {
    if (ptsc[i] < 2) {
      std::cout << "error:" << m_name << " isolate point found ("
                << m_pts[i][0] << "," << m_pts[i][1] << ")\n";
      ++isolatePoints;
    }
  }
  // check edge
  std::vector<int> edgec(m_edges.size(), 0);
  for (const auto &cell : m_cells)
    for (int e : cell)
      ++edgec.at(e);
  // A boundary edge has one incident cell. Only unused edges are isolated.
  int isolateEdges = std::count(edgec.begin(), edgec.end(), 0);
  // check boundary definition
  int negJac = 0;
  for (size_t i = 0; i < m_cells.size(); ++i) {
    double jac = ElementArea(i);
    if (jac <= 0.) {
      std::vector<int> tmppts;
      GetFacePts(i, tmppts);
      std::cout << "error:" << m_name << " element " << i << " at ("
                << m_pts[tmppts[0]][0] << ", " << m_pts[tmppts[0]][1]
                << ") has negative Jacobi " << jac << "\n";
      ++negJac;
    }
  }
  std::cout << "Mesh Check summaries " << m_name << "\n";
  std::cout << "Number of isolated points " << isolatePoints << "/"
            << m_pts.size() << "\n";
  std::cout << "Number of isolated edges " << isolateEdges << "/"
            << m_edges.size() << "\n";
  std::cout << "Number of negative Jacobi elements " << negJac << "/"
            << m_cells.size() << "\n";
}

int MeshRegion::AddElement(std::vector<std::vector<double>> pts) {
  if (m_edgesIndex.size() != m_edges.size())
    rebuildEdgesIndex();
  // merge points
  std::map<int, int> ptsMap;
  for (unsigned int i = 0; i < pts.size(); ++i) {
    int pId;
    if (pointIsExist(pts[i], pId)) {
      ptsMap[i] = pId;
    } else {
      m_pts.push_back(pts[i]);
      ptsMap[i] = m_pts.size() - 1;
      m_bndPts.insert(m_pts.size() - 1);
    }
  }
  // merge edges
  std::map<int, int> edgeMap;
  for (unsigned int i = 0; i < pts.size(); ++i) {
    std::vector<int> e;
    e.push_back(ptsMap[i]);
    e.push_back(ptsMap[(i + 1) % pts.size()]);
    std::set<int> es;
    es.insert(e[0]);
    es.insert(e[1]);
    if (m_edgesIndex.find(es) == m_edgesIndex.end()) {
      m_edges.push_back(e);
      edgeMap[i] = m_edges.size() - 1;
      m_edgesIndex[es] = m_edges.size() - 1;
    } else {
      edgeMap[i] = m_edgesIndex[es];
    }
  }
  // merge cells
  std::vector<int> c;
  for (int k = 0; k < pts.size(); ++k) {
    c.push_back(edgeMap[k]);
  }
  m_cells.push_back(c);
  return 0;
}

void MeshRegion::FixMesh() {
  for (size_t i = 0; i < m_cells.size(); ++i) {
    double jac = ElementArea(i);
    if (jac <= 0.) {
      if (m_cells[i].size() == 4)
        std::reverse(m_cells[i].begin(), m_cells[i].end());
      else if (m_cells[i].size() == 3) {
        int tmp = m_cells[i][1];
        m_cells[i][1] = m_cells[i][0];
        m_cells[i][0] = tmp;
      }
    }
  }
}

double MeshRegion::ElementArea(int index) {
  std::vector<int> pts;
  GetFacePts(index, pts);
  std::vector<std::vector<double>> p;
  for (size_t i = 0; i < pts.size(); ++i) {
    p.push_back(m_pts[pts[i]]);
  }
  double x0 = 0., y0 = 0, x1 = 0., y1 = 0.;
  if (pts.size() == 3) {
    x0 = p[1][0] - p[0][0];
    y0 = p[1][1] - p[0][1];
    x1 = p[2][0] - p[1][0];
    y1 = p[2][1] - p[1][1];
  } else {
    x0 = p[2][0] - p[0][0];
    y0 = p[2][1] - p[0][1];
    x1 = p[3][0] - p[1][0];
    y1 = p[3][1] - p[1][1];
  }
  double jac = 0.5 * (x0 * y1 - x1 * y0);
  return jac;
}

void MeshRegion::GetFacePts(int index, std::vector<int> &pts) {
  pts.clear();
  if (m_cells.size() <= index) {
    return;
  }
  int ne = m_cells[index].size();
  for (int i = 0; i < ne; ++i) {
    int e0 = m_cells[index][i];
    int e1 = m_cells[index][(i + 1) % ne];
    if (m_edges[e0][0] == m_edges[e1][0] || m_edges[e0][0] == m_edges[e1][1]) {
      pts.push_back(m_edges[e0][1]);
    } else {
      pts.push_back(m_edges[e0][0]);
    }
  }
}

void MeshRegion::GetBoundBox(std::vector<double> &box) {
  box.resize(6);
  box[0] = std::numeric_limits<double>::max();
  box[2] = std::numeric_limits<double>::max();
  box[4] = std::numeric_limits<double>::max();
  box[1] = std::numeric_limits<double>::lowest();
  box[3] = std::numeric_limits<double>::lowest();
  box[5] = std::numeric_limits<double>::lowest();
  for (const auto &p : m_pts) {
    for (size_t i = 0; i < p.size(); ++i) {
      box[2 * i] = std::min(box[2 * i], p[i]);
      box[2 * i + 1] = std::max(box[2 * i + 1], p[i]);
    }
  }
}

int MeshRegion::RemoveElements(void *ptsFunc) {
  // loop through edges and empty points to be removed
  bool (*ptsFunction)(std::vector<double>) =
      (bool (*)(std::vector<double>))ptsFunc;
  std::set<int> edgesToRemove;
  for (size_t e = 0; e < m_edges.size(); ++e) {
    for (const auto &p : m_edges[e]) {
      if (m_pts[p].size() > 0 && ptsFunction(m_pts[p])) {
        m_pts[p].resize(0);
        edgesToRemove.insert(e);
      } else if (m_pts[p].size() == 0) {
        edgesToRemove.insert(e);
      }
    }
  }
  // remove points and build the new point index
  std::map<int, int> ptsmap;
  std::vector<std::vector<double>> oldpts = m_pts;
  m_pts.clear();
  for (size_t p = 0; p < oldpts.size(); ++p) {
    if (oldpts[p].size()) {
      ptsmap[p] = m_pts.size();
      m_pts.push_back(oldpts[p]);
    }
  }
  // remove edges and build the new edge index
  std::map<int, int> edgemap;
  std::vector<std::vector<int>> oldedge = m_edges;
  m_edges.clear();
  for (size_t e = 0; e < oldedge.size(); ++e) {
    if (edgesToRemove.find(e) == edgesToRemove.end()) {
      edgemap[e] = m_edges.size();
      for (size_t i = 0; i < 2; ++i) {
        if (ptsmap.find(oldedge[e][i]) == ptsmap.end()) {
          std::cout << "error when removing points in RemoveElements"
                    << std::endl;
        }
        oldedge[e][i] = ptsmap[oldedge[e][i]];
      }
      m_edges.push_back(oldedge[e]);
    }
  }
  // remove cells
  std::vector<std::vector<int>> oldcells = m_cells;
  m_cells.clear();
  for (size_t c = 0; c < oldcells.size(); ++c) {
    bool keep = true;
    for (auto e : oldcells[c]) {
      if (edgesToRemove.find(e) != edgesToRemove.end()) {
        keep = false;
      }
    }
    if (keep) {
      for (size_t e = 0; e < oldcells[c].size(); ++e) {
        oldcells[c][e] = edgemap[oldcells[c][e]];
      }
      m_cells.push_back(oldcells[c]);
    }
  }
  ResetBndPts();
  rebuildEdgesIndex();
  return oldcells.size() - m_cells.size();
}

static double getSinAngle(std::vector<double> p0, std::vector<double> p1,
                          std::vector<double> p2) {
  double x0 = p1[0] - p0[0];
  double y0 = p1[1] - p0[1];
  double x1 = p2[0] - p1[0];
  double y1 = p2[1] - p1[1];
  return (x0 * y1 - y0 * x1) / sqrt(x0 * x0 + y0 * y0) /
         sqrt(x1 * x1 + y1 * y1);
}

std::vector<std::vector<int>> MeshRegion::splitBoundaryPts(double angle) {
  std::vector<std::vector<int>> allbndpts = extractBoundaryPoints();
  return splitBoundaryPts(allbndpts, angle);
}

std::vector<std::vector<int>>
MeshRegion::splitBoundaryPts(std::vector<std::vector<int>> &allbndpts,
                             double angle, bool closeLoops) {
  std::vector<std::vector<int>> res;
  double sinangle = sin(angle);
  for (auto &bnd : allbndpts) {
    std::vector<int> split;
    for (size_t i = 0; i < bnd.size(); ++i) {
      int im1 = (i - 1 + bnd.size()) % bnd.size();
      int ip1 = (i + 1 + bnd.size()) % bnd.size();
      double a =
          fabs(getSinAngle(m_pts[bnd[im1]], m_pts[bnd[i]], m_pts[bnd[ip1]]));
      if (a > sinangle) {
        split.push_back(i);
      }
    }
    // std::cout << "split size " << split.size() << std::endl;
    if (split.size() > 1) {
      for (int i = 0; i < split.size() - 1; ++i) {
        std::vector<int> bn;
        for (int j = split[i]; j <= split[i + 1]; ++j) {
          bn.push_back(bnd[j]);
        }
        res.push_back(bn);
      }
      std::vector<int> bn;
      for (int j = split[split.size() - 1]; j <= split[0] + bnd.size(); ++j) {
        bn.push_back(bnd[j % bnd.size()]);
      }
      res.push_back(bn);
    } else {
      res.push_back(bnd);
      if (closeLoops)
        res.back().push_back(bnd.front());
    }
  }
  return res;
}