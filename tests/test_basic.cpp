#include <iostream>
#include <vector>
#include <cassert>

#include "acc/bvh_tree_faces.h"
#include "acc/bvh_tree_points.h"
#include "math/vector.h"
#include "acc/defines.h"

void test_mesh_bvh() {
    std::cout << "Testing Mesh BVH..." << std::endl;
    
    using BVHTree = acc::BVHTree<uint32_t, math::Vec3f>;
    
    // Create a simple triangle mesh
    std::vector<uint32_t> faces = {0, 1, 2};
    std::vector<math::Vec3f> vertices = {
        {0.0f, 0.0f, 0.0f},
        {1.0f, 0.0f, 0.0f},
        {0.0f, 1.0f, 0.0f}
    };
    
    // Build BVH
    auto bvh = BVHTree::create(faces, vertices);
    assert(bvh != nullptr);
    
    // Test intersection
    acc::Ray<math::Vec3f> ray;
    ray.origin = {0.2f, 0.2f, -1.0f};
    ray.dir = {0.0f, 0.0f, 1.0f};
    ray.tmin = 0.0f;
    ray.tmax = 10.0f;
    
    BVHTree::Hit hit;
    bool intersected = bvh->intersect(ray, &hit);
    assert(intersected);
    assert(hit.idx == 0); // Should hit the first (and only) triangle
    
    // Test IO
    assert(bvh->saveTo("test_mesh.bin"));
    auto loaded_bvh = BVHTree::load("test_mesh.bin");
    assert(loaded_bvh != nullptr);
    
    // Test intersection with loaded BVH
    BVHTree::Hit loaded_hit;
    bool loaded_intersected = loaded_bvh->intersect(ray, &loaded_hit);
    assert(loaded_intersected);
    assert(loaded_hit.idx == 0);
    
    std::cout << "Mesh BVH test passed!" << std::endl;
}

void test_points_bvh() {
    std::cout << "Testing Points BVH..." << std::endl;
    
    using BVHTreePoints = acc::BVHTreePoints<uint32_t, math::Vec3f>;
    
    // Create a simple point cloud
    std::vector<math::Vec3f> points = {
        {0.0f, 0.0f, 0.0f},
        {1.0f, 0.0f, 0.0f}
    };
    float radius = 0.1f;
    
    // Build BVH
    auto bvh = BVHTreePoints::create(points, radius);
    assert(bvh != nullptr);
    
    // Test single hit intersection
    acc::Ray<math::Vec3f> ray;
    ray.origin = {0.05f, 0.05f, -1.0f};
    ray.dir = {0.0f, 0.0f, 1.0f};
    ray.tmin = 0.0f;
    ray.tmax = 10.0f;
    
    BVHTreePoints::Hit hit;
    bool intersected = bvh->intersect(ray, &hit);
    assert(intersected);
    assert(hit.idx == 0); // Should hit the first point
    
    // Test multi-hit intersection
    BVHTreePoints::MultiHit multi_hit;
    bool multi_intersected = bvh->intersect(ray, &multi_hit);
    assert(multi_intersected);
    assert(multi_hit.mIdx.size() >= 1);
    
    // Test IO
    assert(bvh->saveTo("test_points.bin"));
    auto loaded_bvh = BVHTreePoints::load("test_points.bin");
    assert(loaded_bvh != nullptr);
    
    // Test intersection with loaded BVH
    BVHTreePoints::Hit loaded_hit;
    bool loaded_intersected = loaded_bvh->intersect(ray, &loaded_hit);
    assert(loaded_intersected);
    assert(loaded_hit.idx == 0);
    
    std::cout << "Points BVH test passed!" << std::endl;
}

int main() {
    std::cout << "=== Running BVH Tests ===" << std::endl;
    
    try {
        test_mesh_bvh();
        test_points_bvh();
        
        std::cout << "=== All tests passed! ===" << std::endl;
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Test failed: " << e.what() << std::endl;
        return 1;
    } catch (...) {
        std::cerr << "Unknown test failure" << std::endl;
        return 1;
    }
}
