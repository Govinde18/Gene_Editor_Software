"""Source-coordinate focus ranges. Viewing never crops or renumbers the document."""
from dataclasses import dataclass


@dataclass(frozen=True)
class FocusRegion:
    start:int
    end:int
    length:int
    circular:bool=False

    def __post_init__(self):
        if any(type(value) is not int for value in (self.start,self.end,self.length)) or not self.length>0 or not 0<=self.start<self.length or not 0<self.end<=self.length:
            raise ValueError('Choose an existing, nonempty DNA region.')
        if self.start>=self.end and not self.circular:raise ValueError('An end before the start requires circular DNA.')

    @property
    def ranges(self):
        # Reference order keeps the displayed coordinate ruler increasing.
        if self.start==self.end:return [(0,self.length)]
        return [(0,self.end),(self.start,self.length)] if self.start>=self.end else [(self.start,self.end)]

    @property
    def size(self):return sum(b-a for a,b in self.ranges)

    def intersections(self,start,end):return [(max(start,a),min(end,b)) for a,b in self.ranges if max(start,a)<min(end,b)]

    def contains(self,position,*,caret=False):return any(a<=position<=(b if caret else b-1) for a,b in self.ranges)

    def line_indices(self,width):
        if type(width) is not int or width<=0:raise ValueError('Line width must be positive.')
        return sorted({line for a,b in self.ranges for line in range(a//width,(b-1)//width+1)})

    def clamp(self,position,line=None,width=None):
        intervals=self.ranges if line is None else self.intersections(line*width,min(self.length,(line+1)*width))
        if not intervals:intervals=self.ranges
        if any(a<=position<=b for a,b in intervals):return position
        return min((boundary for interval in intervals for boundary in interval),key=lambda value:abs(value-position))
