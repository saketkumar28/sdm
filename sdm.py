import random
import math
import copy

# --- 1. SDM & XT PARAMETERS ---
NUM_CORES = 7
NUM_SLOTS = 350
XT_THRESHOLD = 1  # Max number of adjacent cores allowed to use the same slot

# 7-Core Adjacency Map 
XT_ADJACENCY = {
    0: [1, 2, 3, 4, 5, 6], # Center core touches all outer cores
    1: [0, 6, 2],          # Outer cores touch the center and two neighbors
    2: [0, 1, 3],
    3: [0, 2, 4],
    4: [0, 3, 5],
    5: [0, 4, 6],
    6: [0, 5, 1]
}

# --- 2. NETWORK TOPOLOGY (6-Node Graph) ---
graph = [
    [   0, 1000, 1200,    0,    0,    0], # Node 1
    [1000,    0,  600,  800, 1000,    0], # Node 2
    [1200,  600,    0,    0,  800,    0], # Node 3
    [   0,  800,    0,    0,  600, 1000], # Node 4
    [   0, 1000,  800,  600,    0, 1200], # Node 5
    [   0,    0,    0, 1000, 1200,    0]  # Node 6
]

nodes = ['1', '2', '3', '4', '5', '6']

edges = []
for i in range(len(graph)):
    for j in range(i + 1, len(graph)):
        if graph[i][j] != 0:
            edges.append((nodes[i], nodes[j]))

# Initialize the Master Grid (rsa) - 7 Cores, 350 Slots per edge
global rsa
rsa = {}
for i, j in edges:
    link = frozenset([i, j])
    rsa[link] = [[0] * NUM_SLOTS for _ in range(NUM_CORES)]

mod_formats = [
    {'name': 'BPSK', 'capacity': 12.5, 'efficiency': 1, 'reach': 4000},
    {'name': 'QPSK', 'capacity': 25, 'efficiency': 2, 'reach': 2000},
    {'name': '8-QAM', 'capacity': 37.5, 'efficiency': 3, 'reach': 1000},
    {'name': '16-QAM', 'capacity': 50, 'efficiency': 4, 'reach': 500}
]

request_log = []

# --- 3. HELPER FUNCTIONS ---
def show_slots():
    print("\nCurrent Slot Usage:")
    for links, cores in rsa.items():
        node_a, node_b = sorted(list(links))
        print(f"Link {node_a} - {node_b} :")
        for c in range(NUM_CORES):
            print(f"  Core {c}: {cores[c][:40]}... (truncated)") 

def dijkstra(source, destination):
    n = len(graph)
    visited = [False] * n
    distance = [9999] * n
    previous = [None] * n
    distance[source] = 0

    for _ in range(n):
        min_distance = 9999
        current_node = None
        for i in range(n):
            if not visited[i] and distance[i] < min_distance:
                min_distance = distance[i]
                current_node = i

        if current_node is None: break

        visited[current_node] = True
        for neighbor in range(n):
            if graph[current_node][neighbor] > 0 and not visited[neighbor]:
                new_distance = distance[current_node] + graph[current_node][neighbor]
                if new_distance < distance[neighbor]:
                    distance[neighbor] = new_distance
                    previous[neighbor] = current_node

    path = []
    node = destination
    while node is not None:
        path.insert(0, node)
        node = previous[node]

    if distance[destination] < 9999:
        return [nodes[i] for i in path], distance[destination]
    else:
        return None, None

# --- 4. FIRST LONGEST REACH (FLR-RA) SEGMENTATION ---
def flr_segmentation(path):
    segments = []
    current_source_idx = 0
    max_reach = 4000 # BPSK max reach
    
    while current_source_idx < len(path) - 1:
        farthest_idx = -1
        
        # Probe forward
        for probe_idx in range(current_source_idx + 1, len(path)):
            sub_path = path[current_source_idx:probe_idx + 1]
            
            sub_dist = 0
            for i in range(len(sub_path) - 1):
                u = nodes.index(sub_path[i])
                v = nodes.index(sub_path[i+1])
                sub_dist += graph[u][v]
                
            if sub_dist <= max_reach:
                farthest_idx = probe_idx
            else:
                break # Too far, stop probing
                
        if farthest_idx == -1:
            return None # Impossible to even reach the next node
            
        # Store the segment and its distance
        segment_path = path[current_source_idx:farthest_idx + 1]
        seg_dist = 0
        for i in range(len(segment_path) - 1):
            u = nodes.index(segment_path[i])
            v = nodes.index(segment_path[i+1])
            seg_dist += graph[u][v]
            
        segments.append({'path': segment_path, 'dist': seg_dist})
        current_source_idx = farthest_idx # New source is the regenerator node
        
    return segments

# --- 5. XT-AWARE SDM ALLOCATOR ---
def allocate_7core_xt_aware(path, slots_needed):
    total_slots = slots_needed + 1  
    
    for core in range(NUM_CORES):
        for start_slot in range(NUM_SLOTS - total_slots + 1):
            check = True
            
            for i in range(len(path)-1):
                first_node = path[i]
                second_node = path[i+1]
                subpath = frozenset([first_node, second_node])
                
                # 1. Check if slots are physically free on THIS core
                segment = rsa[subpath][core][start_slot:start_slot + total_slots]
                if 1 in segment or 'G' in segment:
                    check = False
                    break
                    
                # 2. CROSSTALK (XT) CHECK
                xt_count = 0
                for adj_core in XT_ADJACENCY[core]:
                    adj_segment = rsa[subpath][adj_core][start_slot:start_slot + total_slots]
                    if 1 in adj_segment:
                        xt_count += 1
                        
                if xt_count > XT_THRESHOLD:
                    check = False
                    break
                    
            # 3. Allocate if it passed both checks
            if check:
                for i in range(len(path)-1):
                    u = path[i]
                    v = path[i+1]
                    sub = frozenset([u,v])
                    for s in range(start_slot, start_slot + slots_needed):
                        rsa[sub][core][s] = 1
                    rsa[sub][core][start_slot + slots_needed] = 'G' 
                
                print(f"    -> Allocated slots {start_slot} to {start_slot + total_slots - 1} on Core {core} for segment {path}")
                return True
                
    print(f"    -> Allocation FAILED for segment {path}: No XT-safe contiguous slots available.")
    return False

# --- 6. MASTER REQUEST HANDLER ---
def request(source, destination):
    global rsa
    path, sp_length = dijkstra(source, destination)

    if not path:
        return

    bandwidth = random.randint(100, 201) 
    print(f"\n--- Request: {nodes[source]} to {nodes[destination]} | Demand: {bandwidth} Gbps | Total Dist: {sp_length} km ---")

    # 1. Apply FLR-RA Segmentation
    segments = flr_segmentation(path)
    
    if not segments:
        print("  -> FAILURE: Path contains a single link exceeding max reach (4000km).")
        request_log.append({'source': nodes[source], 'destination': nodes[destination], 'success': False})
        return

    # 2. Create a backup of the network state for rollback
    backup_rsa = copy.deepcopy(rsa)
    
    request_success = True
    regens_used = len(segments) - 1

    # 3. Process Each Segment
    for seg in segments:
        seg_path = seg['path']
        seg_dist = seg['dist']
        
        # Find best modulation for this specific segment
        valid_mods = [m for m in mod_formats if m['reach'] >= seg_dist]
        if not valid_mods:
            request_success = False
            break
            
        best_mod = max(valid_mods, key=lambda x: x['efficiency'])
        slots_needed = math.ceil(bandwidth / (best_mod['capacity'] * best_mod['efficiency']))
        
        # Try to allocate this segment
        allocated = allocate_7core_xt_aware(seg_path, slots_needed)
        
        if not allocated:
            request_success = False
            break

    # 4. Finalize Request (Commit or Rollback)
    if request_success:
        print(f"  -> SUCCESS: Path fully provisioned using {regens_used} regenerators.")
        request_log.append({'source': nodes[source], 'destination': nodes[destination], 'success': True})
    else:
        print("  -> FAILURE: Could not allocate spectrum for all segments. Rolling back.")
        rsa = backup_rsa # Rollback to prevent partial allocations
        request_log.append({'source': nodes[source], 'destination': nodes[destination], 'success': False})

# --- 7. SIMULATION EXECUTION ---
for i in range(len(graph)):
    for j in range(len(graph)):
        if i!=j:
            request(i, j)

show_slots()

print("\n--- FINAL RESULTS ---")
fail_count = sum(1 for req in request_log if not req['success'])
print(f"Total Requests: {len(request_log)}")
print(f"Failed Requests: {fail_count}")
print(f"Fail Probability (BBR): {float(fail_count/len(request_log)):.4f}")