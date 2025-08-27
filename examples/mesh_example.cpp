#include <iostream>
#include <vector>

#include "acc/bvh_tree_faces.h"
#include "math/vector.h"

int main() {
    using BVHTree = acc::BVHTree<uint32_t, math::Vec3f>;
    
    std::cout << "=== Mesh BVH Example ===" << std::endl;
    
    // Create a simple triangle mesh (two triangles forming a quad)
    std::vector<uint32_t> faces = {
        0, 1, 2,  // First triangle
        0, 2, 3   // Second triangle
    };
    
    std::vector<math::Vec3f> vertices = {
        {0.0f, 0.0f, 0.0f},  // Vertex 0
        {1.0f, 0.0f, 0.0f},  // Vertex 1
        {1.0f, 1.0f, 0.0f},  // Vertex 2
        {0.0f, 1.0f, 0.0f}   // Vertex 3
    };
    
    std::cout << "Building BVH tree for mesh with " 
              << faces.size() / 3 << " triangles and " 
              << vertices.size() << " vertices..." << std::endl;
    
    // Build BVH tree
    auto bvh = BVHTree::create(faces, vertices);
    
    std::cout << "BVH tree built successfully!" << std::endl;
    
    // Test ray intersection
    acc::Ray<math::Vec3f> ray;
    ray.origin = {0.5f, 0.5f, -1.0f};
    ray.dir = {0.0f, 0.0f, 1.0f};
    ray.tmin = 0.0f;
    ray.tmax = 10.0f;
    
    BVHTree::Hit hit;
    if (bvh->intersect(ray, &hit)) {
        std::cout << "Ray hit triangle " << hit.idx 
                  << " at distance " << hit.t << std::endl;
        std::cout << "Barycentric coordinates: (" 
                  << hit.bcoords[0] << ", " 
                  << hit.bcoords[1] << ", " 
                  << hit.bcoords[2] << ")" << std::endl;
    } else {
        std::cout << "Ray missed the mesh" << std::endl;
    }
    
    // Test ray that should miss
    ray.origin = {2.0f, 2.0f, -1.0f};
    if (bvh->intersect(ray, &hit)) {
        std::cout << "Unexpected hit!" << std::endl;
    } else {
        std::cout << "Ray correctly missed the mesh" << std::endl;
    }
    
    // Save BVH to file
    std::cout << "Saving BVH tree to file..." << std::endl;
    if (bvh->saveTo("mesh_bvh.bin")) {
        std::cout << "BVH tree saved to mesh_bvh.bin" << std::endl;
    } else {
        std::cout << "Failed to save BVH tree" << std::endl;
    }
    
    // Load BVH from file
    std::cout << "Loading BVH tree from file..." << std::endl;
    auto loaded_bvh = BVHTree::load("mesh_bvh.bin");
    if (loaded_bvh) {
        std::cout << "BVH tree loaded successfully!" << std::endl;
        
        // Test intersection with loaded BVH
        ray.origin = {0.5f, 0.5f, -1.0f};
        if (loaded_bvh->intersect(ray, &hit)) {
            std::cout << "Loaded BVH: Ray hit triangle " << hit.idx 
                      << " at distance " << hit.t << std::endl;
        }
    } else {
        std::cout << "Failed to load BVH tree" << std::endl;
    }
    
    std::cout << "=== Example completed ===" << std::endl;
    return 0;
}
