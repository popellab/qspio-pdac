import React from 'react';

interface ReliabilityStarsProps {
  reliability: 'HIGH' | 'MEDIUM' | 'LOW' | 'UNKNOWN';
  size?: 'small' | 'medium' | 'large';
}

export function ReliabilityStars({ reliability, size = 'medium' }: ReliabilityStarsProps) {
  const getStarCount = (reliability: string): number => {
    switch (reliability) {
      case 'HIGH': return 3;
      case 'MEDIUM': return 2;
      case 'LOW': return 1;
      default: return 0;
    }
  };

  const getStarSize = (size: string): string => {
    switch (size) {
      case 'small': return '12px';
      case 'large': return '20px';
      default: return '16px';
    }
  };

  const starCount = getStarCount(reliability);
  const starSize = getStarSize(size);

  return (
    <span
      className="reliability-stars"
      style={{
        fontSize: starSize,
        color: '#fbbf24', // Yellow color for stars
        letterSpacing: '1px'
      }}
      title={`${reliability} reliability (${starCount}/3 stars)`}
    >
      {'★'.repeat(starCount)}{'☆'.repeat(3 - starCount)}
    </span>
  );
}
