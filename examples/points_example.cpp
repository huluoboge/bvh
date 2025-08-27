#include <iostream>
#include <vector>

#include "acc/bvh_tree_points.h"
#include "math/vector.h"

int main() {
    using BVHTreePoints = acc::BVHTreePoints<uint32_t, math::Vec3f>;
    
    std::cout << "=== Points BVH Example ===" << std::endl;
    
    // Create a simple point cloud
    std::vector<math::Vec3f> points = {
        {0.0f, 0.0f, 0.0f},  // Point 0
        {1.0f, 0.0f, 0.0f},  // Point 1
        {0.0f, 1.0f, 0.0f},  // Point 2
        {0.0f, 0.0f, 1.0f},  // Point 3
        {0.5f, 0.5f, 0.0f}   // Point 4
    };
    
    float point_radius = 0.1f;
    
    std::cout << "Building BVH tree for point cloud with " 
              << points.size() << " points (radius: " 
              << point_radius << ")..." << std::endl;
    
    // Build BVH tree
    auto bvh = BVHTreePoints::create(points, point_radius);
    
    std::cout << "BVH tree built successfully!" << std::endl;
    
    // Test single hit intersection
    acc::Ray<math::Vec3f> ray;
    ray.origin = {0.5f, 0.5f, -1.0f};
    ray.dir = {0.0f, 0.0f, 1.0f};
    ray.tmin = 0.0f;
    ray.tmax = 10.0f;
    
    BVHTreePoints::Hit hit;
    if (bvh->intersect(ray, &hit)) {
        std::cout << "Single hit: Ray hit point " << hit.idx 
                  << " at distance " << hit.t << std::endl;
    } else {
        std::cout << "Single hit: Ray missed all points" << std::endl;
    }
    
    // Test multi-hit intersection
    BVHTreePoints::MultiHit multi_hit;
    if (bvh->intersect(ray, &multi_hit)) {
        std::cout << "Multi hit: Ray hit " << multi_hit.mIdx.size() << " points:" << std::endl;
        for (size_t i = 0; i < multi_hit.mIdx.size(); ++i) {
            std::cout << "  Point " << multi_hit.mIdx[i] 
                      << " at distance " << multi_hit.ts[i] << std::endl;
        }
    } else {
        std::cout << "Multi hit: Ray missed all points" << std::endl;
    }
    
    // Test ray that should miss
    ray.origin = {2.0f, 2.0f, -1.0f};
    if (bvh->intersect(ray, &hit)) {
        std::cout << "Unexpected hit!" << std::endl;
    } else {
        std::cout << "Ray correctly missed all points" << std::endl;
    }
    
    // Save BVH to file
    std::cout << "Saving BVH tree to file..." << std::endl;
    if (bvh->saveTo("points_bvh.bin")) {
        std::cout << "BVH tree saved to points_bvh.bin" << std::endl;
    } else {
        std::cout << "Failed to save BVH tree" << std::endl;
    }
    
    // Load BVH from file
    std::cout << "Loading BVH tree from file..." << std::endl;
    auto loaded_bvh = BVHTreePoints::load("points_bvh.bin");
    if (loaded_bvh) {
        std::cout << "BVH tree loaded successfully!" << std::endl;
        
        // Test intersection with loaded BVH
        ray.origin = {0.5f, 0.5f, -1.0f};
        if (loaded_bvh->intersect(ray, &hit)) {
            std::cout << "Loaded BVH: Ray hit point " << hit.idx 
                      << " at distance " << hit.t << std::endl;
        }
    } else {
        std::cout << "Failed to load BVH tree" << std::endl;
    }
    
    std::cout << "=== Example completed ===" << std::endl;
    return 0;
}
