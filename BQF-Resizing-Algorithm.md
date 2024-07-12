## Core concept

The key idea behind the resizing algorithm is to efficiently double (or multiply by 2^n) the size of the Backpack Quotient Filter (BQF) without recalculating all the hashes. This is achieved by intelligently redistributing the existing elements based on their remainders.

## The Role of offset counters

Offset counters are crucial to the algorithm's efficiency. They help maintain the correct order and positioning of elements in the resized filter, accounting for runs and clusters without needing to recalculate hashes.

### What are offset counters?

- Offset counters are counters that keep track of how many slots an element needs to be shifted from its base position in the resized filter.
- We maintain an array of offsets counters, one for each possible new starting bit of the quotient (2 offset counters for doubling, 2^n offset counters for multiplying by 2^n).

### Why offset counters are essential

1. **Handling Runs and Preserving Order**: 
   - Elements with the same quotient form runs, sorted by remainder.
   - In the resized filter, these runs may split based on their remainder's new leading bit(s).
   - Offset counters ensure that elements within a run maintain their relative order, even when the run is split across different parts of the resized filter.

2. **Managing Clusters Efficiently**: 
   - Clusters (collisions between runs) in the original filter may resolve or change in the resized filter.
   - Offset counters allow elements to be placed directly in their final positions, handling cluster reorganization without need for sorting or multiple passes through the data.

3. **Accurate Positioning**: 
   - Offset counters ensure each element is placed correctly relative to others sharing the same new quotient prefix.
   - By incrementing offset counters after each insertion and decrementing after each quotient, the algorithm maintains the structure of runs and clusters in the resized filter.

4. **Handling Filter Circularity**: 
   - Swapping offset counters when looping back to the start ensures correct positioning for elements that wrap around the filter, preserving the circular nature of the BQF.

5. **Enabling Efficient Redistribution**: 
   - Offset counters allow for a single-pass algorithm, placing elements directly in their final positions.
   - This eliminates the need for rehashing or complex reorganization procedures, significantly improving the resize operation's speed.

## Algorithm Details

1. **Initialization**:
   - Create a new filter of size |F| × 2^n where |F| is the size of the filter
   - Initialize an array of 2^n offset counters to 0

2. **Scanning the Original Filter**:
   - Start from the first empty slot (to handle circular nature efficiently)
   - Iterate through each quotient in the original filter

3. **Processing Each Quotient**:
   - If the quotient is occupied:
     a. Retrieve the run of elements for this quotient
     b. For each element in the run:
        - Extract n bits from the remainder to add to the quotient
        - Calculate new quotient and remainder
        - Determine which sub-filter the element belongs to (based on new leading bits)
        - Insert the element at: new quotient + offset counters[sub filter index]
        - Increment the corresponding offset counter

4. **Updating Metadata**:
   - Set Occupied and Runend bits for the new positions
   - Update Offset metadata for blocks

5. **Offset_counters Management**:
   - After processing each quotient, decrement all offset counters (minimum 0)
   - When looping back to the start of the filter, swap offset counters values

## Advantages

This algorithm leverages the existing structure of the BQF to perform resizing efficiently, with offset counters playing a crucial role in maintaining correct element positioning and relationships. By using offset counters, the algorithm achieves O(N) time complexity while using minimal extra memory, significantly faster than rehashing all elements, making it both time and space efficient. This approach preserves the logical organization of the BQF without requiring full reconstruction, maintaining the data structure's integrity throughout the resize operation.