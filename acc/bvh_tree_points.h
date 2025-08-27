/*
 * Copyright (C) 2015, Nils Moehrle
 * All rights reserved.
 *
 * This software may be modified and distributed under the terms
 * of the BSD 3-Clause license. See the LICENSE.txt file for details.
 */

#ifndef ACC_BVHTREE_POINTS_HEADER
#define ACC_BVHTREE_POINTS_HEADER

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <deque>
#include <limits>
#include <stack>
#include <thread>
#include <fstream>
#include <iostream>

#include "primitives.h"

ACC_NAMESPACE_BEGIN

template <typename IdxType, typename Vec3fType>
class BVHTreePoints {
public:
    typedef std::shared_ptr<BVHTreePoints<IdxType, Vec3fType>> Ptr;
    typedef std::shared_ptr<const BVHTreePoints<IdxType, Vec3fType>> ConstPtr;

    typedef acc::Ray<Vec3fType> Ray;
    struct Hit {
        /* Parameter of the ray (distance of hit location). */
        float t;
        /* Index of the struck point. */
        IdxType idx;
    };

    struct MultiHit {
        std::vector<IdxType> mIdx;
        std::vector<float> ts;
    };

private:
    static constexpr IdxType NAI = std::numeric_limits<IdxType>::max();

    typedef acc::AABB<Vec3fType> AABB;

    struct Node {
        typedef IdxType ID;
        IdxType first;
        IdxType last;
        ID left;
        ID right;
        AABB aabb;
    };

    struct Bin {
        IdxType n;
        AABB aabb;
    };

    std::vector<IdxType> indices;
    std::vector<Vec3fType> points;
    float radius;
    std::atomic<IdxType> num_nodes;
    std::vector<Node> nodes;
    typename Node::ID create_node(IdxType first, IdxType last)
    {
        typename Node::ID node_id = num_nodes++;
        Node& node = nodes[node_id];
        node.first = first;
        node.last = last;
        node.left = NAI;
        node.right = NAI;
        node.aabb.min = Vec3fType(inf);
        node.aabb.max = Vec3fType(-inf);
        return node_id;
    }

    std::pair<typename Node::ID, typename Node::ID> sbsplit(typename Node::ID node_id,
        std::vector<AABB> const& aabbs);
    std::pair<typename Node::ID, typename Node::ID> bsplit(typename Node::ID node_id,
        std::vector<AABB> const& aabbs);
    std::pair<typename Node::ID, typename Node::ID> ssplit(typename Node::ID node_id,
        std::vector<AABB> const& aabbs);
    void split(typename Node::ID, std::vector<AABB> const& aabbs,
        std::atomic<int>* num_threads);

    bool intersect(Ray const& ray, typename Node::ID node_id, Hit* hit) const;
    bool intersect(Ray const& ray, typename Node::ID node_id, MultiHit* hit) const;

public:
    static Ptr create(std::vector<Vec3fType> const& points,
        float radius, // point radius
        int max_threads = std::thread::hardware_concurrency())
    {
        return Ptr(new BVHTreePoints(points, radius, max_threads));
    }

    template <class C>
    static C convert(BVHTreePoints const& bvh_tree);

    /* Constructs the BVH tree using the Surface Area Heuristic as
     * published in
     * "On fast Construction of SAH-based Bounding Volume Hierarchies"
     * by Ingo Wald (IEEE Symposium on Interactive Ray Tracing 2007)
     *
     * The mesh should be given as triangle index list and
     * a vector containing the 3D positions. */
    BVHTreePoints(std::vector<Vec3fType> const& points,
        float radius, // point radius
        int max_threads = std::thread::hardware_concurrency());
    
    /* Default constructor for loading from file */
    BVHTreePoints() : num_nodes(0), radius(0.0f) {}

    bool intersect(Ray ray, Hit* hit_ptr) const;
    bool intersect(Ray ray, MultiHit* hit_ptr) const;
    
    bool saveTo(const std::string& file) const;
    bool loadFrom(const std::string& file);
    
    static Ptr load(const std::string& file)
    {
        Ptr temp(new BVHTreePoints());
        if (temp->loadFrom(file)) {
            return temp;
        } else {
            return Ptr();
        }
    }
};

template <typename IdxType, typename Vec3fType>
constexpr IdxType BVHTreePoints<IdxType, Vec3fType>::NAI;

#define NUM_BINS 64
template <typename IdxType, typename Vec3fType>
void BVHTreePoints<IdxType, Vec3fType>::split(typename Node::ID node,
    std::vector<AABB> const& aabbs,
    std::atomic<int>* num_threads)
{

    typename Node::ID left, right;
    if ((*num_threads -= 1) >= 1) {
        std::tie(left, right) = sbsplit(node, aabbs);
        if (left != NAI && right != NAI) {
            std::thread other(&BVHTreePoints::split, this, left, std::cref(aabbs), num_threads);
            split(right, aabbs, num_threads);
            other.join();
        }
    } else {
        std::deque<typename Node::ID> queue;
        queue.push_back(node);
        while (!queue.empty()) {
            typename Node::ID node = queue.back();
            queue.pop_back();
            std::tie(left, right) = sbsplit(node, aabbs);
            if (left != NAI && right != NAI) {
                queue.push_back(left);
                queue.push_back(right);
            }
        }
    }
    *num_threads += 1;
}

template <typename IdxType, typename Vec3fType>
std::pair<typename BVHTreePoints<IdxType, Vec3fType>::Node::ID, typename BVHTreePoints<IdxType, Vec3fType>::Node::ID>
BVHTreePoints<IdxType, Vec3fType>::sbsplit(typename Node::ID node_id,
    std::vector<AABB> const& aabbs)
{
    Node const& node = nodes[node_id];
    IdxType n = node.last - node.first;
    if (n > NUM_BINS) {
        return bsplit(node_id, aabbs);
    } else {
        return ssplit(node_id, aabbs);
    }
}

template <typename IdxType, typename Vec3fType>
std::pair<typename BVHTreePoints<IdxType, Vec3fType>::Node::ID, typename BVHTreePoints<IdxType, Vec3fType>::Node::ID>
BVHTreePoints<IdxType, Vec3fType>::bsplit(typename Node::ID node_id,
    std::vector<AABB> const& aabbs)
{
    Node& node = nodes[node_id];
    IdxType n = node.last - node.first;

    std::array<Bin, NUM_BINS> bins;
    std::array<AABB, NUM_BINS> right_aabbs;
    std::vector<IdxType> bin(n);

    float min_cost = std::numeric_limits<float>::infinity();
    std::pair<IdxType, char> split;
    for (char d = 0; d < 3; ++d) {
        float min = node.aabb.min[d];
        float max = node.aabb.max[d];
        for (Bin& bin : bins) {
            bin = { 0, { Vec3fType(inf), Vec3fType(-inf) } };
        }
        for (std::size_t i = node.first; i < node.last; ++i) {
            AABB const& aabb = aabbs[indices[i]];
            char idx = ((mid(aabb, d) - min) / (max - min)) * (NUM_BINS - 1);
            bins[idx].aabb += aabb;
            bins[idx].n += 1;
            bin[i - node.first] = idx;
        }

        right_aabbs[NUM_BINS - 1] = bins[NUM_BINS - 1].aabb;
        for (std::size_t i = NUM_BINS - 1; i > 0; --i) {
            right_aabbs[i - 1] = bins[i - 1].aabb + right_aabbs[i];
        }

        AABB left_aabb = bins[0].aabb;
        std::size_t nl = bins[0].n;
        for (std::size_t idx = 1; idx < NUM_BINS; ++idx) {
            std::size_t nr = n - nl;
            float cost = (surface_area(left_aabb) / surface_area(node.aabb) * nl
                + surface_area(right_aabbs[idx]) / surface_area(node.aabb) * nr);
            if (cost <= min_cost) {
                min_cost = cost;
                split = std::make_pair(d, idx);
            }

            nl += bins[idx].n;
            left_aabb += bins[idx].aabb;
        }
    }

    if (min_cost >= n)
        return std::make_pair(NAI, NAI);

    char d;
    IdxType sidx;
    std::tie(d, sidx) = split;

    float min = node.aabb.min[d];
    float max = node.aabb.max[d];
    for (Bin& bin : bins) {
        bin = { 0, { Vec3fType(inf), Vec3fType(-inf) } };
    }
    for (std::size_t i = node.first; i < node.last; ++i) {
        AABB const& aabb = aabbs[indices[i]];
        char idx = ((mid(aabb, d) - min) / (max - min)) * (NUM_BINS - 1);
        bins[idx].aabb += aabb;
        bins[idx].n += 1;
        bin[i - node.first] = idx;
    }

    IdxType l = node.first;
    IdxType r = node.last - 1;
    while (l < r) {
        if (bin[l - node.first] < sidx) {
            l += 1;
            continue;
        }
        if (bin[r - node.first] >= sidx) {
            r -= 1;
            continue;
        }
        std::swap(bin[l - node.first], bin[r - node.first]);
        std::swap(indices[l], indices[r]);
    }
    assert(l == r);
    std::size_t m = bin[(l & r) - node.first] >= sidx ? (l & r) : (l & r) + 1;

    node.left = create_node(node.first, m);
    node.right = create_node(m, node.last);
    for (std::size_t idx = 0; idx < NUM_BINS; ++idx) {
        if (idx < sidx) {
            nodes[node.left].aabb += bins[idx].aabb;
        } else {
            nodes[node.right].aabb += bins[idx].aabb;
        }
    }

    return std::make_pair(node.left, node.right);
}

template <typename IdxType, typename Vec3fType>
std::pair<typename BVHTreePoints<IdxType, Vec3fType>::Node::ID, typename BVHTreePoints<IdxType, Vec3fType>::Node::ID>
BVHTreePoints<IdxType, Vec3fType>::ssplit(typename Node::ID node_id, std::vector<AABB> const& aabbs)
{
    Node& node = nodes[node_id];
    IdxType n = node.last - node.first;

    float min_cost = std::numeric_limits<float>::infinity();
    std::pair<char, IdxType> split;
    std::vector<AABB> right_aabbs(n);
    for (char d = 0; d < 3; ++d) {
        std::sort(indices.begin() + node.first, indices.begin() + node.last,
            [&aabbs, d](IdxType first, IdxType second) -> bool {
                return mid(aabbs[first], d) < mid(aabbs[second], d)
                    || (mid(aabbs[first], d) == mid(aabbs[second], d)
                        && first < second);
            });

        right_aabbs[n - 1] = aabbs[indices[node.last - 1]];
        for (IdxType i = node.last - 1; i > node.first; --i) {
            right_aabbs[i - 1 - node.first] = aabbs[indices[i - 1]]
                + right_aabbs[i - node.first];
        }
        node.aabb = right_aabbs[0];

        AABB left_aabb = aabbs[indices[node.first]];
        for (IdxType i = node.first + 1; i < node.last; ++i) {
            IdxType nl = i - node.first;
            IdxType nr = n - nl;
            float cost = (surface_area(left_aabb) / surface_area(node.aabb) * nl
                + surface_area(right_aabbs[nl]) / surface_area(node.aabb) * nr);
            if (cost <= min_cost) {
                min_cost = cost;
                split = std::make_pair(d, i);
            }

            left_aabb += aabbs[indices[i]];
        }
    }

    if (min_cost >= n)
        return std::make_pair(NAI, NAI);

    char d;
    IdxType i;
    std::tie(d, i) = split;
    std::sort(indices.begin() + node.first, indices.begin() + node.last,
        [&aabbs, d](std::size_t first, std::size_t second) -> bool {
            return mid(aabbs[first], d) < mid(aabbs[second], d)
                || (mid(aabbs[first], d) == mid(aabbs[second], d)
                    && first < second);
        });

    node.left = create_node(node.first, i);
    node.right = create_node(i, node.last);
    return std::make_pair(node.left, node.right);
}

template <typename IdxType, typename Vec3fType>
BVHTreePoints<IdxType, Vec3fType>::BVHTreePoints(
    std::vector<Vec3fType> const& points,
    float radius,
    int max_threads)
    : num_nodes(0)
{
    this->radius = radius;
    std::size_t num_points = points.size();
    std::vector<AABB> aabbs(num_points);
    /* Initialize vector with upper bound of nodes. */
    nodes.resize(2 * num_points - 1);

    /* Initialize root node. */
    Node& root = nodes[create_node(0, num_points)];
    for (std::size_t i = 0; i < aabbs.size(); ++i) {
        calculate_aabb(points[i], radius, &aabbs[i]);
        root.aabb += aabbs[i];
    }
    indices.resize(aabbs.size());
    for (std::size_t i = 0; i < indices.size(); ++i) {
        indices[i] = i;
    }

    std::atomic<int> num_threads(max_threads);
    split(0, aabbs, &num_threads);

    this->points.resize(points.size());
    for (std::size_t i = 0; i < indices.size(); ++i) {
        this->points[i] = points[indices[i]];
    }
    nodes.resize(num_nodes);
}

template <typename IdxType, typename Vec3fType>
bool BVHTreePoints<IdxType, Vec3fType>::intersect(Ray const& ray, typename Node::ID node_id, Hit* hit) const
{
    Node const& node = nodes[node_id];
    bool ret = false;
    for (std::size_t i = node.first; i < node.last; ++i) {
        float t;
// Vec3fType bcoords;
#if 0
        if (acc::intersect(ray, points[i], radius, &t)) {
            if (t > hit->t)
                continue;
            hit->idx = indices[i];
            hit->t = t;
            // hit->bcoords = bcoords;
            ret = true;
        }
#else
        AABB aabb;
        calculate_aabb(points[i], radius, &aabb);
        if (acc::intersect(ray, aabb, &t)) {
            if (t > hit->t)
                continue;
            hit->idx = indices[i];
            hit->t = t;
            // hit->bcoords = bcoords;
            ret = true;
        }
#endif
    }
    return ret;
}

template <typename IdxType, typename Vec3fType>
bool BVHTreePoints<IdxType, Vec3fType>::intersect(Ray const& ray, typename Node::ID node_id, MultiHit* hit) const
{
    Node const& node = nodes[node_id];
    bool ret = false;
    for (std::size_t i = node.first; i < node.last; ++i) {
        float t;
#if 0
        if (acc::intersect(ray, points[i], radius, &t)) {
            if (t > ray.tmax)
                continue;
            hit->mIdx.emplace_back(indices[i]);
            hit->ts.emplace_back(t);
            ret = true;
        }
#else
        AABB aabb;
        calculate_aabb(points[i], radius, &aabb);
        if (acc::intersect(ray, aabb, &t)) {
            if (t > ray.tmax)
                continue;
            hit->mIdx.emplace_back(indices[i]);
            hit->ts.emplace_back(t);
            ret = true;
        }
#endif
    }
    return ret;
}

template <typename IdxType, typename Vec3fType>
bool BVHTreePoints<IdxType, Vec3fType>::intersect(Ray ray, Hit* hit_ptr) const
{
    Hit hit;
    hit.t = std::numeric_limits<float>::infinity();
    std::stack<typename Node::ID> s;

    s.push(0);
    while (!s.empty()) {
        typename Node::ID node_id = s.top();
        s.pop();
        Node const& node = nodes[node_id];
        if (node.left != NAI && node.right != NAI) {
            float tmin_left, tmin_right;
            bool left = acc::intersect(ray, nodes[node.left].aabb, &tmin_left);
            bool right = acc::intersect(ray, nodes[node.right].aabb, &tmin_right);
            if (left && right) {
                if (tmin_left < tmin_right) {
                    s.push(node.right);
                    s.push(node.left);
                } else {
                    s.push(node.left);
                    s.push(node.right);
                }
            } else {
                if (right)
                    s.push(node.right);
                if (left)
                    s.push(node.left);
            }
        } else {
            if (intersect(ray, node_id, &hit)) {
                ray.tmax = hit.t;
            }
        }
    }

    *hit_ptr = hit;

    return hit.t < std::numeric_limits<float>::infinity();
}

template <typename IdxType, typename Vec3fType>
bool BVHTreePoints<IdxType, Vec3fType>::intersect(Ray ray, MultiHit* hit_ptr) const
{
    MultiHit hit;
    std::stack<typename Node::ID> s;

    s.push(0);
    while (!s.empty()) {
        typename Node::ID node_id = s.top();
        s.pop();
        Node const& node = nodes[node_id];
        if (node.left != NAI && node.right != NAI) {
            float tmin_left, tmin_right;
            bool left = acc::intersect(ray, nodes[node.left].aabb, &tmin_left);
            bool right = acc::intersect(ray, nodes[node.right].aabb, &tmin_right);
            if (left && right) {
                if (tmin_left < tmin_right) {
                    s.push(node.right);
                    s.push(node.left);
                } else {
                    s.push(node.left);
                    s.push(node.right);
                }
            } else {
                if (right)
                    s.push(node.right);
                if (left)
                    s.push(node.left);
            }
        } else {
            if (intersect(ray, node_id, &hit)) {
                // ray.tmax = hit.t;
            }
        }
    }

    *hit_ptr = hit;
    return !hit.mIdx.empty();
}

template <typename IdxType, typename Vec3fType>
bool BVHTreePoints<IdxType, Vec3fType>::saveTo(const std::string& file) const
{
    std::ofstream ofs(file, std::ios::out | std::ios::binary | std::ios::trunc);
    if (!ofs)
        return false;

    int version = 1;
    ofs.write((char*)&version, sizeof(int));
    int idxSize = sizeof(IdxType);
    int typeSize = sizeof(typename Vec3fType::Scalar);

    ofs.write((char*)&idxSize, sizeof(int));
    ofs.write((char*)&typeSize, sizeof(int));

    // Save radius
    ofs.write((char*)&radius, sizeof(float));

    size_t n = indices.size();
    ofs.write((char*)&n, sizeof(size_t));
    for (size_t i = 0; i < n; ++i) {
        ofs.write((char*)&indices[i], sizeof(indices[i]));
    }

    n = points.size();
    ofs.write((char*)&n, sizeof(size_t));
    for (size_t i = 0; i < n; ++i) {
        ofs.write((char*)&points[i][0], sizeof(points[i][0]));
        ofs.write((char*)&points[i][1], sizeof(points[i][1]));
        ofs.write((char*)&points[i][2], sizeof(points[i][2]));
    }

    n = num_nodes;
    ofs.write((char*)&n, sizeof(size_t));
    n = nodes.size();
    ofs.write((char*)&n, sizeof(size_t));
    for (size_t i = 0; i < n; ++i) {
        ofs.write((char*)&nodes[i].first, sizeof(nodes[i].first));
        ofs.write((char*)&nodes[i].last, sizeof(nodes[i].last));
        ofs.write((char*)&nodes[i].left, sizeof(nodes[i].left));
        ofs.write((char*)&nodes[i].right, sizeof(nodes[i].right));

        ofs.write((char*)&nodes[i].aabb.min[0], sizeof(nodes[i].aabb.min[0]));
        ofs.write((char*)&nodes[i].aabb.min[1], sizeof(nodes[i].aabb.min[1]));
        ofs.write((char*)&nodes[i].aabb.min[2], sizeof(nodes[i].aabb.min[2]));
        ofs.write((char*)&nodes[i].aabb.max[0], sizeof(nodes[i].aabb.max[0]));
        ofs.write((char*)&nodes[i].aabb.max[1], sizeof(nodes[i].aabb.max[1]));
        ofs.write((char*)&nodes[i].aabb.max[2], sizeof(nodes[i].aabb.max[2]));
    }
    return bool(ofs);
}

template <typename IdxType, typename Vec3fType>
bool BVHTreePoints<IdxType, Vec3fType>::loadFrom(const std::string& file)
{
    std::ifstream ifs(file, std::ios::in | std::ios::binary);
    if (!ifs)
        return false;
    
    int version = 1;
    ifs.read((char*)&version, sizeof(int));
    if (version != 1) {
        std::cout << "[ERROR],version is not " << 1 << std::endl;
        return false;
    }
    
    int idxSize = sizeof(IdxType);
    int typeSize = sizeof(typename Vec3fType::Scalar);
    int inIdxSize, inTypeSize;
    ifs.read((char*)&inIdxSize, sizeof(int));
    ifs.read((char*)&inTypeSize, sizeof(int));

    if (idxSize != inIdxSize || typeSize != inTypeSize) {
        std::cout << "[ERROR] read file ,because of the input IdxType or Vec3fType does not match" << std::endl;
        return false;
    }

    // Load radius
    ifs.read((char*)&radius, sizeof(float));

    indices.clear();
    points.clear();
    num_nodes = 0;
    nodes.clear();

    size_t n;
    ifs.read((char*)&n, sizeof(size_t));
    indices.resize(n);
    for (size_t i = 0; i < n; ++i) {
        ifs.read((char*)&indices[i], sizeof(indices[i]));
    }

    ifs.read((char*)&n, sizeof(size_t));
    points.resize(n);
    for (size_t i = 0; i < n; ++i) {
        ifs.read((char*)&points[i][0], sizeof(points[i][0]));
        ifs.read((char*)&points[i][1], sizeof(points[i][1]));
        ifs.read((char*)&points[i][2], sizeof(points[i][2]));
    }

    ifs.read((char*)&n, sizeof(size_t));
    std::atomic_store(&num_nodes, IdxType(n));

    ifs.read((char*)&n, sizeof(size_t));
    nodes.resize(n);

    for (size_t i = 0; i < n; ++i) {
        ifs.read((char*)&nodes[i].first, sizeof(nodes[i].first));
        ifs.read((char*)&nodes[i].last, sizeof(nodes[i].last));
        ifs.read((char*)&nodes[i].left, sizeof(nodes[i].left));
        ifs.read((char*)&nodes[i].right, sizeof(nodes[i].right));
        ifs.read((char*)&nodes[i].aabb.min[0], sizeof(nodes[i].aabb.min[0]));
        ifs.read((char*)&nodes[i].aabb.min[1], sizeof(nodes[i].aabb.min[1]));
        ifs.read((char*)&nodes[i].aabb.min[2], sizeof(nodes[i].aabb.min[2]));
        ifs.read((char*)&nodes[i].aabb.max[0], sizeof(nodes[i].aabb.max[0]));
        ifs.read((char*)&nodes[i].aabb.max[1], sizeof(nodes[i].aabb.max[1]));
        ifs.read((char*)&nodes[i].aabb.max[2], sizeof(nodes[i].aabb.max[2]));
    }
    return bool(ifs);
}

ACC_NAMESPACE_END

#endif /* ACC_BVHTREE_HEADER */
